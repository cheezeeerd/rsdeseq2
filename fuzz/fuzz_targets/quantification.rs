#![no_main]

// The body lives beside the readers; a property test there runs it too.
libfuzzer_sys::fuzz_target!(|data: &[u8]| {
    let directory = std::env::temp_dir().join(format!("rsdeseq2-fuzz-{}", std::process::id()));
    if std::fs::create_dir_all(&directory).is_ok() {
        rsdeseq2::io::fuzz_quantification(&directory, data);
    }
});
