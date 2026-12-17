use bio_types::sequence::SequenceReadPairOrientation;

use super::{
    depth_observation::DepthObservation,
    read_observation::{ProcessedReadObservation, Strand},
};

#[derive(Debug, Getters, MutGetters, Default)]
#[getset(get = "pub", get_mut = "pub(crate)")]
pub struct Pileup {
    read_observations: Vec<ProcessedReadObservation>,
    depth_observations: Vec<DepthObservation>,
    n_filtered_out_observations: usize,
}

impl Pileup {
    pub(crate) fn new(
        read_observations: Vec<ProcessedReadObservation>,
        depth_observations: Vec<DepthObservation>,
    ) -> Self {
        Self {
            read_observations,
            depth_observations,
            n_filtered_out_observations: 0,
        }
    }

    /// Remove all non-standard alignments from pileup (softclipped observations, non-standard read orientations).
    pub(crate) fn remove_nonstandard_alignments(
        &mut self,
        omit_read_orientation_bias: bool,
    ) -> bool {
        // METHOD: this can be helpful to get cleaner SNV and MNV calls. Support for those should be
        // solely driven by standard alignments, that are in expected orientation.
        // Otherwise called SNVs can be artifacts of near SVs.
        let n_orig = self.read_observations.len();
        self.read_observations.retain(|obs| {
            omit_read_orientation_bias
                || (obs.read_orientation == SequenceReadPairOrientation::F1R2
                    || obs.read_orientation == SequenceReadPairOrientation::F2R1
                    || obs.read_orientation == SequenceReadPairOrientation::None)
        });
        self.n_filtered_out_observations += n_orig - self.read_observations.len();

        self.n_filtered_out_observations > 0
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.read_observations.is_empty() && self.depth_observations.is_empty()
    }

    /// Split the pileup into observations from the original top (forward) and the original bottom
    /// (reverse) strand.
    pub(crate) fn split_by_strand(&self) -> (Pileup, Pileup) {
        let (forward, reverse): (Vec<_>, Vec<_>) = self
            .read_observations
            .iter()
            .cloned()
            .partition(|obs| !is_original_reverse_strand(obs));
        // TODO: Not available for depth observation
        (
            Pileup::new(forward, Vec::new()),
            Pileup::new(reverse, Vec::new()),
        )
    }
}

/// True if the observation stems from the original bottom strand
fn is_original_reverse_strand(obs: &ProcessedReadObservation) -> bool {
    match obs.read_orientation {
        SequenceReadPairOrientation::F2R1 | SequenceReadPairOrientation::R1F2 => true,
        SequenceReadPairOrientation::F1R2 | SequenceReadPairOrientation::R2F1 => false,
        SequenceReadPairOrientation::None => !obs.paired && obs.strand == Strand::Reverse,
        // TODO: handle unknown strand explicitly, for now treated as forward
        _ => false,
    }
}
