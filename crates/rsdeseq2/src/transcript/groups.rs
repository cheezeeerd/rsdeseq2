//! Transcript-to-gene index in input order.
use crate::errors::{DeseqError, invalid_dimensions, invalid_options};
use std::collections::HashMap;

/// Which gene each transcript belongs to.
///
/// Genes keep the order of their first transcript, so results do not depend on
/// how labels are sorted.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FeatureGroups {
    names: Vec<String>,
    group_of: Vec<Option<usize>>,
    starts: Vec<usize>,
    members: Vec<usize>,
}

impl FeatureGroups {
    /// Group transcripts by gene label; `None` leaves a transcript out.
    pub fn from_labels<S: AsRef<str>>(labels: &[Option<S>]) -> Result<Self, DeseqError> {
        let mut index = HashMap::new();
        let mut names = Vec::new();
        let group_of = labels
            .iter()
            .map(|label| {
                label.as_ref().map(|label| {
                    *index.entry(label.as_ref()).or_insert_with(|| {
                        names.push(label.as_ref().to_string());
                        names.len() - 1
                    })
                })
            })
            .collect();
        Self::from_indices(group_of, names)
    }

    /// Group transcripts by a zero-based index into `names`.
    pub fn from_indices(
        group_of: Vec<Option<usize>>,
        names: Vec<String>,
    ) -> Result<Self, DeseqError> {
        let mut starts = vec![0_usize; names.len() + 1];
        for &group in group_of.iter().flatten() {
            if group >= names.len() {
                return Err(invalid_dimensions("gene index", names.len(), group));
            }
            starts[group + 1] += 1;
        }
        if starts.iter().skip(1).any(|&size| size == 0) {
            return Err(invalid_options("every gene needs at least one transcript"));
        }
        for group in 0..names.len() {
            starts[group + 1] += starts[group];
        }
        let mut next = starts.clone();
        let mut members = vec![0; starts[names.len()]];
        for (feature, &group) in group_of.iter().enumerate() {
            if let Some(group) = group {
                members[next[group]] = feature;
                next[group] += 1;
            }
        }
        Ok(Self {
            names,
            group_of,
            starts,
            members,
        })
    }

    /// Number of transcripts, including those without a gene.
    pub fn n_features(&self) -> usize {
        self.group_of.len()
    }

    /// Number of genes.
    pub fn n_groups(&self) -> usize {
        self.names.len()
    }

    /// Gene labels.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Gene of a transcript.
    pub fn group_of(&self, feature: usize) -> Option<usize> {
        self.group_of.get(feature).copied().flatten()
    }

    /// Transcripts of a gene, in input order; empty for an unknown gene.
    pub fn members(&self, group: usize) -> &[usize] {
        match (self.starts.get(group), self.starts.get(group + 1)) {
            (Some(&start), Some(&end)) => &self.members[start..end],
            _ => &[],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genes_keep_the_order_of_their_first_transcript() {
        let labels = [Some("b"), Some("a"), None, Some("b"), Some("c")];
        let groups = FeatureGroups::from_labels(&labels).unwrap();
        assert_eq!(groups.names(), ["b", "a", "c"]);
        assert_eq!(groups.members(0), [0, 3]);
        assert_eq!(groups.members(1), [1]);
        assert_eq!(groups.members(9), [0_usize; 0]);
        assert_eq!(groups.group_of(2), None);
        assert_eq!((groups.n_features(), groups.n_groups()), (5, 3));
    }

    #[test]
    fn indices_must_name_a_gene_with_transcripts() {
        let names = vec!["a".to_string(), "b".to_string()];
        assert!(FeatureGroups::from_indices(vec![Some(2)], names.clone()).is_err());
        assert!(FeatureGroups::from_indices(vec![Some(0)], names).is_err());
    }
}
