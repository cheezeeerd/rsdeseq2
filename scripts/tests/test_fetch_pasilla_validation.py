import hashlib
import io
import json
import sys
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import call, patch
from urllib.error import HTTPError

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.references import fetch_pasilla_validation as fetch


class FixtureDownloadTests(unittest.TestCase):
    def unavailable(self, code=503):
        error = HTTPError('https://example.org/fixture', code, 'unavailable', {}, io.BytesIO())
        self.addCleanup(error.close)
        return error

    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        root = Path(stack.enter_context(tempfile.TemporaryDirectory()))
        output = root / fetch.FIXTURE
        output.mkdir(parents=True)
        self.first, self.second = (output / name for name in fetch.DATA_FILES)
        self.first.write_bytes(b'cached')
        (output / 'sha256.json').write_text(json.dumps({
            self.first.name: hashlib.sha256(b'cached').hexdigest(),
            self.second.name: hashlib.sha256(b'expected').hexdigest(),
        }))
        stack.enter_context(patch.object(fetch, 'ROOT', root))
        self.request = stack.enter_context(patch.object(fetch, 'urlopen'))
        self.sleep = stack.enter_context(patch('time.sleep'))

    def test_retries_only_the_missing_file(self):
        self.request.side_effect = [self.unavailable(), self.unavailable(502), io.BytesIO(b'expected')]
        fetch.main()
        self.assertEqual(self.second.read_bytes(), b'expected')
        url = f'{fetch.ARCHIVE}/{fetch.FIXTURE.as_posix()}/{self.second.name}'
        self.assertEqual(self.request.call_args_list, [call(url, timeout=30)] * 3)
        self.assertEqual(self.sleep.call_args_list, [call(1), call(2)])

    def test_propagates_a_persistent_failure(self):
        self.request.side_effect = [self.unavailable(), self.unavailable(), self.unavailable(504)]
        with self.assertRaises(HTTPError) as caught:
            fetch.main()
        self.assertEqual(caught.exception.code, 504)
        self.assertEqual(self.sleep.call_count, 2)
        self.assertFalse(self.second.exists())

    def test_does_not_retry_or_install_missing_or_corrupt_data(self):
        for response, error in [(self.unavailable(404), HTTPError), (io.BytesIO(b'wrong'), ValueError)]:
            with self.subTest(error=error):
                self.request.side_effect = [response]
                with self.assertRaises(error):
                    fetch.main()
                self.sleep.assert_not_called()
                self.assertFalse(self.second.exists())
