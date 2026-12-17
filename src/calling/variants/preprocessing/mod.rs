// Copyright 2016-2019 Johannes Köster, David Lähnemann.
// Licensed under the GNU GPLv3 license (https://opensource.org/licenses/GPL-3.0)
// This file may not be copied, modified, or distributed
// except according to those terms.

use std::collections::HashMap;
use std::fmt::Debug;
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::str;
use std::sync::{Arc, Mutex, RwLock};

use anyhow::{bail, Context, Result};
use bio::stats::LogProb;
use bio_types::genome::{self, AbstractLocus};
use bio_types::sequence::SequenceReadPairOrientation;
use bv::BitVec;
use byteorder::{ByteOrder, LittleEndian};
use itertools::Itertools;
use progress_logger::ProgressLogger;
use rust_htslib::bam::{self, Read as BAMRead};
use rust_htslib::bcf::{self, Read as BCFRead};

use crate::calling::variants::{Call, CallBuilder, VariantBuilder};
use crate::cli;
use crate::errors;
use crate::estimation::alignment_properties::AlignmentProperties;
use crate::reference;
use crate::utils;
use crate::utils::aux_info::AuxInfoCollector;
use crate::utils::collect_variants::VariantInfo;
use crate::utils::variant_buffer::{VariantBuffer, Variants};
use crate::utils::MiniLogProb;
use crate::variants;
use crate::variants::evidence::bases::{bases_to_iupac, complement_base};
use crate::variants::evidence::observations::pileup::Pileup;
use crate::variants::evidence::observations::read_observation::{
    AltLocus, FragmentEnd, ReadObservationBuilder, ReadPosition, Strand,
};
use crate::variants::evidence::realignment::{self, Realignable};
use crate::variants::model::{self, HaplotypeIdentifier};
use crate::variants::sample::MethylationReadtype;
use crate::variants::sample::Sample;
use crate::variants::sample::SampleBuilder;
use crate::variants::types::haplotype_block::HaplotypeBlock;
use crate::variants::types::{breakends::Breakend, Loci};

pub(crate) mod haplotype_feature_index;

use crate::calling::variants::preprocessing::haplotype_feature_index::HaplotypeFeatureIndex;
use crate::VERSION;

/// Represents base conversion events (e.g., bisulfite conversion C->T)
#[derive(Debug, Clone, Default)]
pub(crate) struct BaseConversion {
    /// Maps a sequenced ("to") base to the IUPAC code representing its possible conversion origins.
    conversions_forward: HashMap<u8, u8>,
    conversions_reverse: HashMap<u8, u8>,
}

impl BaseConversion {
    pub(crate) fn from_specs(specs: &[String]) -> anyhow::Result<Self> {
        if specs.is_empty() {
            return Ok(Self::default());
        }
        let mut groups: HashMap<u8, Vec<u8>> = HashMap::new();
        for spec in specs {
            let (from, to) = parse_conversion_specs(spec)?;
            groups.entry(to).or_insert_with(|| vec![to]).push(from);
        }

        let conversions_forward = groups
            .iter()
            .map(|(&to, members)| (to, bases_to_iupac(members)))
            .collect();

        let conversions_reverse = groups
            .iter()
            .map(|(&to, members)| {
                let complemented: Vec<u8> = members.iter().map(|&b| complement_base(b)).collect();
                (complement_base(to), bases_to_iupac(&complemented))
            })
            .collect();

        Ok(Self {
            conversions_forward,
            conversions_reverse,
        })
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.conversions_forward.is_empty()
    }

    /// Replace a base of a read with the IUPAC ambiguity code representing its possible conversion origins, if `--base-conversion` targets it. Otherwise return `base` unchanged.
    #[inline]
    pub(crate) fn convert(&self, base: u8, reverse: bool) -> u8 {
        let map = if reverse {
            &self.conversions_reverse
        } else {
            &self.conversions_forward
        };
        match map.get(&base.to_ascii_uppercase()) {
            Some(&iupac) => iupac,
            None => base,
        }
    }
}

fn parse_conversion_specs(spec: &str) -> anyhow::Result<(u8, u8)> {
    let b: Vec<u8> = spec
        .bytes()
        .filter(u8::is_ascii_alphabetic)
        .map(|c| c.to_ascii_uppercase())
        .collect();
    anyhow::ensure!(
        b.len() == 2,
        "invalid base conversion '{spec}', expected two bases (e.g. C:T)"
    );
    for x in &b {
        anyhow::ensure!(
            matches!(x, b'A' | b'C' | b'G' | b'T'),
            "invalid base '{}' in '{spec}'",
            *x as char
        );
    }
    Ok((b[0], b[1]))
}

#[derive(TypedBuilder)]
pub(crate) struct ObservationProcessor<R: realignment::Realigner + Clone + 'static> {
    alignment_properties: AlignmentProperties,
    max_depth: usize,
    reference_buffer: Arc<reference::Buffer>,
    realigner: R,
    inbcf: PathBuf,
    outbcf: Option<PathBuf>,
    inbam: PathBuf,
    aux_info_fields: Vec<Vec<u8>>,
    min_bam_refetch_distance: u64,
    options: cli::Varlociraptor,
    haplotype_feature_index: HaplotypeFeatureIndex,
    #[builder(default)]
    breakend_group_builders: RwLock<
        HashMap<Vec<u8>, Mutex<Option<variants::types::breakends::BreakendGroupBuilder<R>>>>,
    >,
    #[builder(default)]
    breakend_groups: RwLock<HashMap<Vec<u8>, Mutex<variants::types::breakends::BreakendGroup<R>>>>,
    #[builder(default)]
    haplotype_blocks: RwLock<
        HashMap<HaplotypeIdentifier, Mutex<variants::types::haplotype_block::HaplotypeBlock>>,
    >,
    log_each_record: bool,
    raw_observation_output: Option<PathBuf>,
    report_fragment_ids: bool,
    adjust_prob_mapping: bool,
    atomic_candidate_variants: bool,
    methylation_readtype: Option<MethylationReadtype>,
    methylation_prob_skipped_bases: LogProb,
    variant_heterozygosity_field: Option<Vec<u8>>,
    variant_somatic_effective_mutation_rate_field: Option<Vec<u8>>,
    base_conversion: Arc<BaseConversion>,
}

impl<R: realignment::Realigner + Clone + std::marker::Send + std::marker::Sync>
    ObservationProcessor<R>
{
    fn writer(&self, aux_info_collector: &AuxInfoCollector) -> Result<bcf::Writer> {
        let mut header = bcf::Header::new();

        // register version
        header.push_record(format!("##varlociraptor_preprocess_version={}", VERSION).as_bytes());

        // register tags
        header.push_record(
            b"##INFO=<ID=SVLEN,Number=.,Type=Integer,\
              Description=\"Difference in length between REF and ALT alleles\">",
        );
        header.push_record(
            b"##INFO=<ID=END,Number=1,Type=Integer,\
              Description=\"End position of structural variant (inclusive, 1-based).\">",
        );
        header.push_record(
            b"##INFO=<ID=SVTYPE,Number=1,Type=String,\
              Description=\"Type of structural variant\">",
        );
        header.push_record(
            b"##INFO=<ID=EVENT,Number=1,Type=String,\
              Description=\"ID of event associated to breakend\">",
        );
        header.push_record(
            b"##INFO=<ID=MATEID,Number=.,Type=String,\
              Description=\"ID of mate breakends\">",
        );
        header.push_record(
            b"##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Imprecise structural variation\">"
        );
        header.push_record(
            b"##INFO=<ID=CIPOS,Number=2,Type=Integer,Description=\"Confidence interval around POS for imprecise variants\">"
        );
        header.push_record(
            b"##INFO=<ID=CIEND,Number=2,Type=Integer,Description=\"Confidence interval around END for imprecise variants\">"
        );
        header.push_record(
            b"##INFO=<ID=HETEROZYGOSITY,Number=A,Type=Float,Description=\"PHRED scaled expected heterozygosity of this particular variant (equivalent to population allele frequency)\">"
        );
        header.push_record(
            b"##INFO=<ID=SOMATIC_EFFECTIVE_MUTATION_RATE,Number=A,Type=Float,Description=\"PHRED scaled expected somatic effective mutation rate of this particular variant (see Williams et al. Nature Genetics 2016)\">"
        );

        // register sequences
        for sequence in self.reference_buffer.sequences() {
            header.push_record(
                format!("##contig=<ID={},length={}>", sequence.name, sequence.len).as_bytes(),
            );
        }

        // store observations
        for name in &vec![
            "FRAGMENT_ID",
            "PROB_MAPPING",
            "PROB_ALT",
            "PROB_REF",
            "PROB_MISSED_ALLELE",
            "PROB_SAMPLE_ALT",
            "PROB_DOUBLE_OVERLAP",
            "PROB_HIT_BASE",
            "STRAND",
            "READ_ORIENTATION",
            "READ_POSITION",
            "FRAGMENT_END",
            "SOFTCLIPPED",
            "ALT_INDEL_OPERATIONS",
            "PAIRED",
            "PROB_HOMOPOLYMER_ARTIFACT_OBSERVABLE",
            "PROB_HOMOPOLYMER_VARIANT_OBSERVABLE",
            "HOMOPOLYMER_INDEL_LEN",
            "IS_MAX_MAPQ",
            "ALT_LOCUS",
            "THIRD_ALLELE_EVIDENCE",
            "PROB_CONVERTED",
        ] {
            header.push_record(
                format!("##INFO=<ID={},Number=.,Type=Integer,Description=\"Varlociraptor observations (binary encoded, meant for internal use only).\">", name).as_bytes()
            );
        }

        // store options
        header.push_record(
            format!(
                "##varlociraptor_preprocess_args={}",
                serde_json::to_string(&self.options)?
            )
            .as_bytes(),
        );

        // store observation format version
        header.push_record(
            format!(
                "##varlociraptor_observation_format_version={}",
                OBSERVATION_FORMAT_VERSION
            )
            .as_bytes(),
        );

        aux_info_collector.write_header_info(&mut header);

        Ok(if let Some(ref path) = self.outbcf {
            bcf::Writer::from_path(path, &header, false, bcf::Format::Bcf)
                .context(format!("Unable to write BCF to {}.", path.display()))?
        } else {
            bcf::Writer::from_stdout(&header, false, bcf::Format::Bcf)
                .context("Unable to write BCF to STDOUT.")?
        })
    }

    pub(crate) fn process(&mut self) -> Result<()> {
        let mut bcf_reader = bcf::Reader::from_path(&self.inbcf)?;
        bcf_reader.set_threads(1)?;

        let progress_logger = ProgressLogger::builder()
            .with_items_name("records")
            .with_frequency(std::time::Duration::from_secs(20))
            .start();

        let aux_info_collector = AuxInfoCollector::new(&self.aux_info_fields, &bcf_reader)?;

        let mut bcf_writer = self.writer(&aux_info_collector)?;
        bcf_writer.set_threads(1)?;

        let mut variant_buffer = VariantBuffer::new(
            bcf_reader,
            progress_logger,
            self.log_each_record,
            aux_info_collector,
            self.variant_heterozygosity_field.clone(),
            self.variant_somatic_effective_mutation_rate_field.clone(),
        );

        let mut bam_reader =
            bam::IndexedReader::from_path(&self.inbam).context("Unable to read BAM/CRAM file.")?;
        bam_reader.set_threads(1)?;
        bam_reader
            .set_reference(
                self.reference_buffer.reference_path().expect(
                    "bug: reference buffer seemingly has not been created from reference file",
                ),
            )
            .context("Unable to read reference FASTA")?;
        // Only reads annotated with MM/ML tags need the probability for skipped bases
        let methylation_prob_skipped_bases = match self.methylation_readtype {
            Some(MethylationReadtype::Annotated) => Some(self.methylation_prob_skipped_bases),
            _ => None,
        };

        let mut sample = SampleBuilder::default()
            .max_depth(self.max_depth)
            .report_fragment_ids(self.report_fragment_ids)
            .adjust_prob_mapping(self.adjust_prob_mapping)
            .alignments(
                bam_reader,
                self.alignment_properties.clone(),
                self.min_bam_refetch_distance,
                methylation_prob_skipped_bases,
                Arc::clone(&self.base_conversion),
            )
            .build()
            .unwrap();

        while let Some(variants) = variant_buffer.next()? {
            let calls = self.process_variant(variants, &mut sample)?;
            for call in calls {
                call.write_preprocessed_record(&mut bcf_writer)?;
            }
        }

        Ok(())
    }

    fn write_observations(&self, pileup: &Pileup, variants: &Variants) -> Result<()> {
        if let Some(prefix) = &self.raw_observation_output {
            let path = prefix.join(format!(
                "{}_{}_{}.tsv",
                variants.locus().contig(),
                variants.locus().pos(),
                variants.variant_of_interest().variant()
            ));
            if let Some(parent) = path.parent() {
                std::fs::create_dir_all(parent).with_context(|| {
                    format!(
                        "Failed to create directories for writing observations to {}",
                        parent.to_string_lossy()
                    )
                })?;
            }
            let mut wrt = csv::WriterBuilder::new()
                .delimiter(b'\t')
                .from_path(&path)
                .with_context(|| {
                    format!("failed to write observations to {}", path.to_string_lossy())
                })?;

            for obs in pileup.read_observations().iter() {
                wrt.serialize(obs)?;
            }
        }

        Ok(())
    }

    fn process_variant(&self, variants: Variants, sample: &mut Sample) -> Result<Vec<Call>> {
        let call_builder = |chrom, start, id| {
            let mut builder = CallBuilder::default();
            builder
                .chrom(chrom)
                .pos(start)
                .id({
                    if id == b"." {
                        None
                    } else {
                        Some(id)
                    }
                })
                .heterozygosity(variants.variant_of_interest().heterozygosity())
                .somatic_effective_mutation_rate(
                    variants
                        .variant_of_interest()
                        .somatic_effective_mutation_rate(),
                );
            builder
        };

        match variants.variant_of_interest() {
            VariantInfo {
                variant,
                haplotype: None,
                ..
            } => {
                let mut call = call_builder(
                    variants.locus().contig().as_bytes().to_owned(),
                    variants.locus().pos(),
                    variants.record_info().id().clone(),
                )
                .aux_info(variants.record_info().aux_info().clone())
                .build()
                .unwrap();

                let chrom_seq = self.reference_buffer.seq(variants.locus().contig())?;
                let pileup = self.process_pileup(&variants, sample)?.unwrap(); // only breakends can lead to None, and they are handled below

                self.write_observations(&pileup, &variants)?;

                // add variant information
                call.variant = Some(
                    VariantBuilder::default()
                        .variant(
                            variant,
                            &None,
                            variants.locus().pos() as usize,
                            Some(chrom_seq.as_ref()),
                        )
                        .pileup(Some(Rc::new(pileup)))
                        .build()
                        .unwrap(),
                );
                Ok(vec![call])
            }
            VariantInfo {
                haplotype: Some(haplotype),
                ..
            } => {
                let mut calls = Vec::new();
                // process breakend
                match variants.variant_of_interest().variant() {
                    model::Variant::Breakend { .. } => {
                        match haplotype {
                            HaplotypeIdentifier::Event(event) => {
                                if let Some(pileup) = self.process_pileup(&variants, sample)? {
                                    self.write_observations(&pileup, &variants)?;

                                    let pileup = Rc::new(pileup);
                                    for breakend in self
                                        .breakend_groups
                                        .read()
                                        .unwrap()
                                        .get(event)
                                        .as_ref()
                                        .unwrap()
                                        .lock()
                                        .unwrap()
                                        .breakends()
                                    {
                                        let mut call_builder = call_builder(
                                            breakend.locus().contig().as_bytes().to_owned(),
                                            breakend.locus().pos(),
                                            breakend.id().to_owned(),
                                        );
                                        call_builder.mateid(breakend.mateid().to_owned());
                                        if let Some(ref aux_info) = breakend.aux_info() {
                                            call_builder.aux_info(aux_info.clone());
                                        }
                                        let mut call = call_builder.build().unwrap();

                                        // add variant information
                                        call.variant = Some(
                                            VariantBuilder::default()
                                                .variant(
                                                    &breakend.to_variant(),
                                                    &Some(haplotype.to_owned()),
                                                    breakend.locus().pos() as usize,
                                                    None,
                                                )
                                                .precision(breakend.precision().to_owned())
                                                .pileup(Some(Rc::clone(&pileup)))
                                                .build()
                                                .unwrap(),
                                        );
                                        calls.push(call);
                                    }
                                    // As all records a written, the breakend group can be discarded.
                                    self.breakend_groups.write().unwrap().remove(event);
                                }
                            }
                        }
                    }
                    _ => {
                        // process haplotype block
                        // if this is the last variant in the block
                        if let Some(pileup) = self.process_pileup(&variants, sample)? {
                            self.write_observations(&pileup, &variants)?;

                            let pileup = Rc::new(pileup);
                            {
                                let haplotype_blocks = self.haplotype_blocks.read().unwrap();
                                let haplotype_block = haplotype_blocks
                                    .get(haplotype)
                                    .as_ref()
                                    .unwrap()
                                    .lock()
                                    .unwrap();

                                fn to_call<L: Loci>(
                                    loci: &L,
                                    variant: model::Variant,
                                    reference_buffer: Arc<reference::Buffer>,
                                    haplotype: &HaplotypeIdentifier,
                                    pileup: Rc<Pileup>,
                                ) -> Result<Call> {
                                    if let Some(contig) = loci.contig() {
                                        let mut call = CallBuilder::default()
                                            .chrom(loci.contig().unwrap().as_bytes().to_owned())
                                            .pos(loci.first_pos())
                                            .build()
                                            .unwrap();

                                        let chrom_seq = reference_buffer.seq(contig)?;

                                        // add variant information
                                        call.variant = Some(
                                            VariantBuilder::default()
                                                .variant(
                                                    &variant,
                                                    &Some(haplotype.to_owned()),
                                                    loci.first_pos() as usize,
                                                    Some(chrom_seq.as_ref()),
                                                )
                                                .pileup(Some(Rc::clone(&pileup)))
                                                .build()
                                                .unwrap(),
                                        );
                                        Ok(call)
                                    } else {
                                        unreachable!("bug: unexpected multi-contig variant (must be breakend, which is unsupported for now) in haplotype block");
                                    }
                                }

                                for variant in haplotype_block.variants() {
                                    calls.push(to_call(
                                        variant.loci(),
                                        variant.to_variant_representation(),
                                        Arc::clone(&self.reference_buffer),
                                        haplotype,
                                        Rc::clone(&pileup),
                                    )?);
                                }
                            }
                            // As all records a written, the haplotype block can be discarded.
                            self.haplotype_blocks.write().unwrap().remove(haplotype);
                        }
                    }
                }
                Ok(calls)
            }
        }
    }

    fn process_pileup(&self, variants: &Variants, sample: &mut Sample) -> Result<Option<Pileup>> {
        let interval = |len: u64| {
            genome::Interval::new(
                variants.locus().contig().to_owned(),
                variants.locus().pos()..variants.locus().pos() + len,
            )
        };

        let ref_base = || {
            self.reference_buffer
                .seq(variants.locus().contig())?
                .get(variants.locus().pos() as usize)
                .cloned()
                .ok_or_else(|| -> anyhow::Error {
                    errors::invalid_bcf_record(
                        variants.locus().contig(),
                        variants.locus().pos() as i64,
                        "position larger than reference length",
                    )
                    .into()
                })
        };

        let parse_meth = || -> Result<variants::types::Methylation> {
            let locus = variants.locus().clone();
            let methylation_readtype = self.methylation_readtype;
            if let Some(methylation_readtype) = methylation_readtype {
                Ok(variants::types::Methylation::new(
                    locus,
                    methylation_readtype,
                ))
            } else {
                panic!("Please specify the methylation read type with --methylation-read-type <converted|annotated> in order to process methylation variants.");
            }
        };

        let parse_snv = |alt| -> Result<variants::types::Snv<R>> {
            let locus = variants.locus().clone();
            Ok(variants::types::Snv::new(
                locus,
                ref_base()?,
                alt,
                self.realigner.clone(),
                !self.atomic_candidate_variants,
            ))
        };

        let parse_mnv = |alt: &Vec<u8>| -> Result<variants::types::Mnv<R>> {
            Ok(variants::types::Mnv::new(
                variants.locus().clone(),
                self.reference_buffer
                    .seq(variants.locus().contig())?
                    .get(
                        variants.locus().pos() as usize
                            ..variants.locus().pos() as usize + alt.len(),
                    )
                    .ok_or_else(|| -> anyhow::Error {
                        errors::invalid_bcf_record(
                            variants.locus().contig(),
                            variants.locus().pos() as i64,
                            "MNV exceeds reference length",
                        )
                        .into()
                    })?
                    .to_owned(),
                alt.to_owned(),
                self.realigner.clone(),
                !self.atomic_candidate_variants,
            ))
        };

        let parse_none = || -> Result<variants::types::None> {
            Ok(variants::types::None::new(
                variants.locus().clone(),
                ref_base()?,
            ))
        };

        let parse_deletion =
            |len| variants::types::Deletion::new(interval(len), self.realigner.clone());

        let parse_insertion = |seq: &Vec<u8>| {
            variants::types::Insertion::new(
                variants.locus().clone(),
                seq.to_owned(),
                self.realigner.clone(),
            )
        };

        let parse_inversion = |len| -> Result<variants::types::Inversion<R>> {
            Ok(variants::types::Inversion::new(
                interval(len),
                self.realigner.clone(),
                self.reference_buffer
                    .seq(variants.locus().contig())?
                    .as_ref(),
            ))
        };

        let parse_duplication = |len| -> Result<variants::types::Duplication<R>> {
            Ok(variants::types::Duplication::new(
                interval(len),
                self.realigner.clone(),
                self.reference_buffer
                    .seq(variants.locus().contig())?
                    .as_ref(),
            ))
        };

        let parse_replacement = |ref_allele: &Vec<u8>,
                                 alt_allele: &Vec<u8>|
         -> Result<variants::types::Replacement<R>> {
            variants::types::Replacement::new(
                interval(ref_allele.len() as u64),
                alt_allele.to_owned(),
                self.realigner.clone(),
            )
        };

        let alt_variants = variants
            .alt_variants()
            .filter(|variant_info| {
                !variant_info.variant().is_breakend() && !variant_info.variant().is_none()
            })
            .map(|variant_info| -> Result<Box<dyn Realignable>> {
                Ok(match variant_info.variant() {
                    model::Variant::Methylation() => unreachable!(),
                    model::Variant::Snv(alt) => Box::new(parse_snv(*alt)?),
                    model::Variant::Mnv(alt) => Box::new(parse_mnv(alt)?),
                    model::Variant::Deletion(l) => Box::new(parse_deletion(*l)?),
                    model::Variant::Insertion(seq) => Box::new(parse_insertion(seq)?),
                    model::Variant::Inversion(len) => Box::new(parse_inversion(*len)?),
                    model::Variant::Duplication(len) => Box::new(parse_duplication(*len)?),
                    model::Variant::Replacement {
                        ref_allele,
                        alt_allele,
                    } => Box::new(parse_replacement(ref_allele, alt_allele)?),
                    model::Variant::Breakend { .. } => {
                        unreachable!();
                    }
                    model::Variant::None => {
                        unreachable!();
                    }
                })
            })
            .collect::<Result<Vec<_>>>()?;

        Ok(Some(
            if let Some(ref haplotype) = variants.variant_of_interest().haplotype() {
                match variants.variant_of_interest().variant() {
                    model::Variant::Breakend {
                        ref_allele,
                        spec,
                        precision,
                    } => {
                        let HaplotypeIdentifier::Event(event) = haplotype;
                        {
                            if !self
                                .breakend_group_builders
                                .read()
                                .unwrap()
                                .contains_key(event)
                            {
                                let mut builder =
                                    variants::types::breakends::BreakendGroupBuilder::new();
                                builder.realigner(self.realigner.clone());
                                self.breakend_group_builders
                                    .write()
                                    .unwrap()
                                    .insert(event.to_owned(), Mutex::new(Some(builder)));
                            }
                        }
                        let group_builders = self.breakend_group_builders.read().unwrap();

                        let mut group = group_builders.get(event).unwrap().lock().unwrap();

                        if let Some(group) = group.as_mut() {
                            if let Some(breakend) = Breakend::new(
                                variants.locus().clone(),
                                ref_allele,
                                spec,
                                variants.record_info().id(),
                                variants.record_info().mateid().clone(),
                                precision.clone(),
                                variants.record_info().aux_info().clone(),
                            )? {
                                group.push_breakend(breakend);

                                // If this is the last breakend in the group, process!
                                if self
                                    .haplotype_feature_index
                                    .last_record_index(haplotype)
                                    .unwrap()
                                    == variants.record_info().index()
                                {
                                    // METHOD: last record of the breakend event. Hence, we can extract observations.
                                    if let Some(group) = group.build() {
                                        let breakend_group = Mutex::new(group);
                                        self.breakend_groups
                                            .write()
                                            .unwrap()
                                            .insert(event.to_owned(), breakend_group);
                                        sample.extract_observations(
                                            &*self
                                                .breakend_groups
                                                .read()
                                                .unwrap()
                                                .get(event)
                                                .unwrap()
                                                .lock()
                                                .unwrap(),
                                            &Vec::new(), // Do not consider alt variants in case of breakends
                                        )?
                                    } else {
                                        // skipped with message in the builder
                                        return Ok(None);
                                    }
                                } else {
                                    // Not yet the last one, skip.
                                    return Ok(None);
                                }
                            } else {
                                // Breakend type not supported, remove breakend group.
                                self.breakend_group_builders
                                    .write()
                                    .unwrap()
                                    .insert(event.to_owned(), Mutex::new(None));
                                return Ok(None);
                            }
                        } else {
                            // Breakend group has been removed before because one breakend was invalid.
                            return Ok(None);
                        }
                    }
                    variant => {
                        // other variants are grouped into haplotype blocks
                        if !self
                            .haplotype_blocks
                            .read()
                            .unwrap()
                            .contains_key(haplotype)
                        {
                            // add new haplotype block
                            self.haplotype_blocks
                                .write()
                                .unwrap()
                                .insert(haplotype.to_owned(), Mutex::new(HaplotypeBlock::new()));
                        }
                        let haplotype_blocks = self.haplotype_blocks.read().unwrap();

                        let mut haplotype_block =
                            haplotype_blocks.get(haplotype).unwrap().lock().unwrap();

                        match variant {
                            model::Variant::Methylation() => unreachable!(),
                            model::Variant::Snv(alt) => {
                                haplotype_block.push_variant(Box::new(parse_snv(*alt)?))
                            }
                            model::Variant::Mnv(alt) => {
                                haplotype_block.push_variant(Box::new(parse_mnv(alt)?))
                            }
                            model::Variant::None => {
                                haplotype_block.push_variant(Box::new(parse_none()?))
                            }
                            model::Variant::Deletion(l) => {
                                haplotype_block.push_variant(Box::new(parse_deletion(*l)?))
                            }
                            model::Variant::Insertion(seq) => {
                                haplotype_block.push_variant(Box::new(parse_insertion(seq)?))
                            }
                            model::Variant::Inversion(len) => {
                                haplotype_block.push_variant(Box::new(parse_inversion(*len)?))
                            }
                            model::Variant::Duplication(len) => {
                                haplotype_block.push_variant(Box::new(parse_duplication(*len)?))
                            }
                            model::Variant::Replacement {
                                ref_allele,
                                alt_allele,
                            } => haplotype_block
                                .push_variant(Box::new(parse_replacement(ref_allele, alt_allele)?)),
                            model::Variant::Breakend { .. } => {
                                bail!(errors::Error::HaplotypeBlockWithBreakend);
                            }
                        }

                        // If this is the last variant in the group, process!
                        if self
                            .haplotype_feature_index
                            .last_record_index(haplotype)
                            .unwrap()
                            == variants.record_info().index()
                        {
                            sample.extract_observations(&*haplotype_block, &Vec::new())?
                        } else {
                            return Ok(None);
                        }
                    }
                }
            } else {
                // single variants
                match variants.variant_of_interest().variant() {
                    model::Variant::Snv(alt) => {
                        sample.extract_observations(&parse_snv(*alt)?, &Vec::new())?
                    }
                    model::Variant::Mnv(alt) => {
                        sample.extract_observations(&parse_mnv(alt)?, &alt_variants)?
                    }
                    model::Variant::None => {
                        sample.extract_observations(&parse_none()?, &alt_variants)?
                    }
                    model::Variant::Deletion(l) => {
                        sample.extract_observations(&parse_deletion(*l)?, &alt_variants)?
                    }
                    model::Variant::Insertion(seq) => {
                        sample.extract_observations(&parse_insertion(seq)?, &alt_variants)?
                    }
                    model::Variant::Inversion(len) => {
                        sample.extract_observations(&parse_inversion(*len)?, &alt_variants)?
                    }
                    model::Variant::Duplication(len) => {
                        sample.extract_observations(&parse_duplication(*len)?, &alt_variants)?
                    }
                    model::Variant::Replacement {
                        ref_allele,
                        alt_allele,
                    } => sample.extract_observations(
                        &parse_replacement(ref_allele, alt_allele)?,
                        &alt_variants,
                    )?,
                    model::Variant::Breakend { .. } => unimplemented!(
                        "bug: breakends without haplotype events should be ignored for now"
                    ),
                    model::Variant::Methylation() => {
                        sample.extract_observations(&parse_meth()?, &Vec::new())?
                    }
                }
            },
        ))
    }
}

pub(crate) static OBSERVATION_FORMAT_VERSION: &str = "16";

pub struct Observations {
    pub pileup: Pileup,
    pub is_homopolymer_indel: bool,
}

/// Read observations from BCF record.
pub fn read_observations(record: &mut bcf::Record) -> Result<Observations> {
    fn read_values<T>(record: &mut bcf::Record, tag: &[u8], allow_missing: bool) -> Result<T>
    where
        T: serde::de::DeserializeOwned + Debug + Default,
    {
        let info = record.info(tag).integer()?;
        if allow_missing && info.is_none() {
            return Ok(T::default());
        }
        let raw_values = info.ok_or_else(|| {
            errors::invalid_bcf_record(
                record.contig(),
                record.pos(),
                "No varlociraptor observations found in record.",
            )
        })?;

        // decode from i32 to u16 to u8
        let mut values_u8 = Vec::new();
        for v in raw_values.iter() {
            let mut buf = [0; 2];
            LittleEndian::write_u16(&mut buf, *v as u16);
            values_u8.extend(&buf);
        }

        // deserialize
        let values = bincode::deserialize(&values_u8)?;

        Ok(values)
    }

    let ids: Vec<Option<u64>> = read_values(record, b"FRAGMENT_ID", false)?;
    let prob_mapping: Vec<MiniLogProb> = read_values(record, b"PROB_MAPPING", false)?;
    let prob_ref: Vec<MiniLogProb> = read_values(record, b"PROB_REF", false)?;
    let prob_alt: Vec<MiniLogProb> = read_values(record, b"PROB_ALT", false)?;
    let prob_missed_allele: Vec<MiniLogProb> = read_values(record, b"PROB_MISSED_ALLELE", false)?;
    let prob_sample_alt: Vec<MiniLogProb> = read_values(record, b"PROB_SAMPLE_ALT", false)?;
    let prob_double_overlap: Vec<MiniLogProb> = read_values(record, b"PROB_DOUBLE_OVERLAP", false)?;
    let prob_hit_base: Vec<MiniLogProb> = read_values(record, b"PROB_HIT_BASE", false)?;
    let strand: Vec<Strand> = read_values(record, b"STRAND", false)?;
    let read_orientation: Vec<SequenceReadPairOrientation> =
        read_values(record, b"READ_ORIENTATION", false)?;
    let read_position: Vec<ReadPosition> = read_values(record, b"READ_POSITION", false)?;
    let fragment_end: Vec<FragmentEnd> = read_values(record, b"FRAGMENT_END", false)?;
    let softclipped: BitVec<u8> = read_values(record, b"SOFTCLIPPED", false)?;
    let paired: BitVec<u8> = read_values(record, b"PAIRED", false)?;
    let prob_observable_at_homopolymer_artifact: Vec<Option<MiniLogProb>> =
        read_values(record, b"PROB_HOMOPOLYMER_ARTIFACT_OBSERVABLE", true)?;
    let prob_observable_at_homopolymer_variant: Vec<Option<MiniLogProb>> =
        read_values(record, b"PROB_HOMOPOLYMER_VARIANT_OBSERVABLE", true)?;
    let homopolymer_indel_len: Vec<Option<i8>> =
        read_values(record, b"HOMOPOLYMER_INDEL_LEN", true)?;
    let is_homopolymer_indel = !prob_observable_at_homopolymer_artifact.is_empty();
    let is_max_mapq: BitVec<u8> = read_values(record, b"IS_MAX_MAPQ", false)?;
    let alt_locus: Vec<AltLocus> = read_values(record, b"ALT_LOCUS", false)?;
    let third_allele_evidence: Vec<Option<u32>> =
        read_values(record, b"THIRD_ALLELE_EVIDENCE", false)?;
    // Only present if --base-conversion was used during preprocessing (empty otherwise).
    let prob_converted: Vec<Option<MiniLogProb>> = read_values(record, b"PROB_CONVERTED", true)?;

    let read_obs = (0..prob_mapping.len())
        .map(|i| {
            let mut obs = ReadObservationBuilder::default();
            obs.name(None) // we do not pass the read names to the calling process
                .fragment_id(ids[i])
                .prob_mapping_mismapping(prob_mapping[i].to_logprob())
                .prob_alt(prob_alt[i].to_logprob())
                .prob_ref(prob_ref[i].to_logprob())
                .prob_missed_allele(prob_missed_allele[i].to_logprob())
                .prob_sample_alt(prob_sample_alt[i].to_logprob())
                .prob_overlap(prob_double_overlap[i].to_logprob())
                .prob_hit_base(prob_hit_base[i].to_logprob())
                .strand(strand[i])
                .read_orientation(read_orientation[i])
                .read_position(read_position[i])
                .fragment_end(fragment_end[i])
                .softclipped(softclipped[i as u64])
                .paired(paired[i as u64])
                .is_max_mapq(is_max_mapq[i as u64])
                .alt_locus(alt_locus[i])
                .third_allele_evidence(third_allele_evidence[i])
                .prob_converted(
                    prob_converted
                        .get(i)
                        .and_then(|prob| prob.as_ref().map(|prob| prob.to_logprob())),
                );

            if is_homopolymer_indel {
                obs.homopolymer_indel_len(homopolymer_indel_len[i])
                    .prob_observable_at_homopolymer_artifact(
                        prob_observable_at_homopolymer_artifact[i].map(|prob| prob.to_logprob()),
                    )
                    .prob_observable_at_homopolymer_variant(
                        prob_observable_at_homopolymer_variant[i].map(|prob| prob.to_logprob()),
                    );
            } else {
                obs.homopolymer_indel_len(None)
                    .prob_observable_at_homopolymer_artifact(None)
                    .prob_observable_at_homopolymer_variant(None);
            }
            obs.build().unwrap()
        })
        .collect_vec();

    let depth_obs = Vec::new(); // TODO: read depth observations!

    Ok(Observations {
        pileup: Pileup::new(read_obs, depth_obs),
        is_homopolymer_indel,
    })
}

pub(crate) fn write_observations(pileup: &Pileup, record: &mut bcf::Record) -> Result<()> {
    // TODO: write depth observations
    let read_observations = pileup.read_observations();

    let vec = || Vec::with_capacity(read_observations.len());
    let mut ids = Vec::with_capacity(read_observations.len());
    let mut prob_mapping = vec();
    let mut prob_ref = vec();
    let mut prob_alt = vec();
    let mut prob_missed_allele = vec();
    let mut prob_sample_alt = vec();
    let mut prob_double_overlap = vec();
    let mut strand = Vec::with_capacity(read_observations.len());
    let mut read_orientation = Vec::with_capacity(read_observations.len());
    let mut softclipped: BitVec<u8> = BitVec::with_capacity(read_observations.len() as u64);
    let mut paired: BitVec<u8> = BitVec::with_capacity(read_observations.len() as u64);
    let mut read_position = Vec::with_capacity(read_observations.len());
    let mut fragment_end = Vec::with_capacity(read_observations.len());
    let mut prob_hit_base = vec();
    let mut prob_observable_at_homopolymer_artifact: Vec<Option<MiniLogProb>> =
        Vec::with_capacity(read_observations.len());
    let mut prob_observable_at_homopolymer_variant: Vec<Option<MiniLogProb>> =
        Vec::with_capacity(read_observations.len());
    let mut homopolymer_indel_len: Vec<Option<i8>> = Vec::with_capacity(read_observations.len());
    let mut is_max_mapq: BitVec<u8> = BitVec::with_capacity(read_observations.len() as u64);
    let mut alt_locus = Vec::with_capacity(read_observations.len());
    let mut third_allele_evidence = Vec::with_capacity(read_observations.len());
    let mut prob_converted: Vec<Option<MiniLogProb>> = Vec::with_capacity(read_observations.len());

    let encode_logprob = utils::MiniLogProb::new;
    for obs in read_observations {
        ids.push(obs.fragment_id);
        prob_mapping.push(encode_logprob(obs.prob_mapping()));
        prob_ref.push(encode_logprob(obs.prob_ref()));
        prob_alt.push(encode_logprob(obs.prob_alt()));
        prob_missed_allele.push(encode_logprob(obs.prob_missed_allele));
        prob_sample_alt.push(encode_logprob(obs.prob_sample_alt));
        prob_double_overlap.push(encode_logprob(obs.prob_double_overlap));
        prob_hit_base.push(encode_logprob(obs.prob_hit_base));
        strand.push(obs.strand);
        read_orientation.push(obs.read_orientation);
        softclipped.push(obs.softclipped);
        paired.push(obs.paired);
        read_position.push(obs.read_position);
        fragment_end.push(obs.fragment_end);
        is_max_mapq.push(obs.is_max_mapq);
        alt_locus.push(obs.alt_locus);
        third_allele_evidence.push(obs.third_allele_evidence);
        prob_converted.push(obs.prob_converted.map(encode_logprob));

        prob_observable_at_homopolymer_artifact.push(
            obs.prob_observable_at_homopolymer_artifact
                .map(encode_logprob),
        );
        prob_observable_at_homopolymer_variant.push(
            obs.prob_observable_at_homopolymer_variant
                .map(encode_logprob),
        );
        homopolymer_indel_len.push(obs.homopolymer_indel_len);
    }

    fn push_values<T>(record: &mut bcf::Record, tag: &[u8], values: &T) -> Result<()>
    where
        T: serde::Serialize + Debug,
    {
        // serialize
        let mut encoded_values = bincode::serialize(values)?;

        // add padding zero if length is odd
        if encoded_values.len() % 2 > 0 {
            encoded_values.push(0);
        }

        // Encode as i32 (must first encode as u16, because the maximum i32 is used internally by BCF to indicate vector end)
        // This should not cause much wasted space, because similar (empty) bytes will be compressed away.
        let values_i32 = (0..encoded_values.len())
            .step_by(2)
            .map(|i| LittleEndian::read_u16(&encoded_values[i..i + 2]) as i32)
            .collect_vec();
        // write to record
        record.push_info_integer(tag, &values_i32)?;

        Ok(())
    }

    push_values(record, b"FRAGMENT_ID", &ids)?;
    push_values(record, b"PROB_MAPPING", &prob_mapping)?;
    push_values(record, b"PROB_REF", &prob_ref)?;
    push_values(record, b"PROB_ALT", &prob_alt)?;
    push_values(record, b"PROB_MISSED_ALLELE", &prob_missed_allele)?;
    push_values(record, b"PROB_SAMPLE_ALT", &prob_sample_alt)?;
    push_values(record, b"PROB_DOUBLE_OVERLAP", &prob_double_overlap)?;
    push_values(record, b"STRAND", &strand)?;
    push_values(record, b"READ_ORIENTATION", &read_orientation)?;
    push_values(record, b"SOFTCLIPPED", &softclipped)?;
    push_values(record, b"PAIRED", &paired)?;
    push_values(record, b"READ_POSITION", &read_position)?;
    push_values(record, b"FRAGMENT_END", &fragment_end)?;
    push_values(record, b"PROB_HIT_BASE", &prob_hit_base)?;
    push_values(record, b"IS_MAX_MAPQ", &is_max_mapq)?;
    push_values(record, b"ALT_LOCUS", &alt_locus)?;
    push_values(record, b"THIRD_ALLELE_EVIDENCE", &third_allele_evidence)?;
    if prob_converted.iter().any(|prob| prob.is_some()) {
        // only record values if there is any converted base (i.e. with --base-conversion)
        push_values(record, b"PROB_CONVERTED", &prob_converted)?;
    }

    if prob_observable_at_homopolymer_artifact
        .iter()
        .any(|prob| prob.is_some())
    {
        // only record values if there is any homopolymer error observation
        push_values(
            record,
            b"PROB_HOMOPOLYMER_ARTIFACT_OBSERVABLE",
            &prob_observable_at_homopolymer_artifact,
        )?;
        push_values(
            record,
            b"PROB_HOMOPOLYMER_VARIANT_OBSERVABLE",
            &prob_observable_at_homopolymer_variant,
        )?;
        push_values(record, b"HOMOPOLYMER_INDEL_LEN", &homopolymer_indel_len)?;
    }

    Ok(())
}

pub(crate) fn remove_observation_header_entries(header: &mut bcf::Header) {
    header.remove_info(b"FRAGMENT_ID");
    header.remove_info(b"PROB_MAPPING");
    header.remove_info(b"PROB_REF");
    header.remove_info(b"PROB_ALT");
    header.remove_info(b"PROB_MISSED_ALLELE");
    header.remove_info(b"PROB_SAMPLE_ALT");
    header.remove_info(b"PROB_DOUBLE_OVERLAP");
    header.remove_info(b"STRAND");
    header.remove_info(b"READ_ORIENTATION");
    header.remove_info(b"SOFTCLIPPED");
    header.remove_info(b"PAIRED");
    header.remove_info(b"PROB_HIT_BASE");
    header.remove_info(b"READ_POSITION");
    header.remove_info(b"FRAGMENT_END");
    header.remove_info(b"PROB_HOMOPOLYMER_ARTIFACT_OBSERVABLE");
    header.remove_info(b"PROB_HOMOPOLYMER_VARIANT_OBSERVABLE");
    header.remove_info(b"HOMOPOLYMER_INDEL_LEN");
    header.remove_info(b"IS_MAX_MAPQ");
    header.remove_info(b"ALT_LOCUS");
    header.remove_info(b"THIRD_ALLELE_EVIDENCE");
    header.remove_info(b"PROB_CONVERTED");
}

pub(crate) fn read_preprocess_options<P: AsRef<Path>>(bcfpath: P) -> Result<cli::Varlociraptor> {
    let reader = bcf::Reader::from_path(&bcfpath)?;
    for rec in reader.header().header_records() {
        if let bcf::header::HeaderRecord::Generic { ref key, ref value } = rec {
            if key == "varlociraptor_preprocess_args" {
                return Ok(serde_json::from_str(value)?);
            }
        }
    }
    Err(errors::Error::InvalidObservations {
        path: bcfpath.as_ref().to_owned(),
    }
    .into())
}
