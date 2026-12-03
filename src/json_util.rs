// Copyright (C) 2026 CRV Science Network (https://crvscience.com)
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>.

// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Bryan P. White — CRV Science Network (https://crvscience.com)
// Part of Open Source Ad-hoc Biology Tools (OSABT)

//! Zero-dependency reproducible structured JSON summary export helpers for batch
//! statistical, biodiversity (Darwin Core / eDNA), population-genetics, and CRISPR runs.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use crate::crispr_core::{CrisprGuideCandidate, CrisprNuclease};
use crate::dwc_core::DwcDataset;
use crate::ecosound_dsp::{EcoacousticIndices, WavRecording};
use crate::ecosound_slicer::{BioacousticCallEvent, CallSlicerConfig};
use crate::edna_diversity::CommunityDiversityReport;
use crate::epi_models::{
    CoriRtConfig, DiagnosticStepResult, RoganGladenResult, RtEstimatePoint, SeirParams,
    SeirSimulationResult,
};
use crate::epi_power::StudyPowerPlan;
use crate::flux_leaf::{FvcbAciFit, FvcbLimitationState, LeafAciPoint};
use crate::flux_stream::{StreamDoPoint, StreamMetabolismReport};
use crate::kinetics_core::{GlobalInhibitionFit, MorrisonTightBindingFit};
use crate::plate_curve::{FourParamLogisticFit, PlateAssayQc};
use crate::popgen_core::PopGenFastaReport;
use crate::qpcr_core::{MiqeFlagSeverity, QpcrDatasetAnalysis};
use crate::qpcr_melt::MeltCurveResult;
use crate::survival_core::{KaplanMeierCurve, LogRankTestResult};
use crate::survival_tox::EcotoxLc50Report;
use crate::wildlife_markrecap::{
    ChapmanPetersenEstimate, CjsSurvivalReport, ClosedCaptureSuiteReport, ClosedPopulationEstimate,
};
use crate::wildlife_occupancy::{OccupancySuiteReport, OccupancySurveyPlan};

/// Escapes reserved JSON string characters (`"`, `\`, control bytes) per RFC 8259.
pub fn json_escape(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len() + 8);
    for ch in raw.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c.is_control() => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out
}

/// Formats a floating-point value for valid RFC 8259 JSON (`null` for `NaN` or `±Inf`).
pub fn format_json_f64(value: f64) -> String {
    if value.is_finite() {
        let normalized = if value == 0.0 { 0.0 } else { value };
        format!("{normalized:.6}")
    } else {
        String::from("null")
    }
}

/// Typed scalar value inside a reproducible [`BatchRunSummary`].
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum BatchMetricValue {
    Int(i64),
    Usize(usize),
    Float(f64),
    Bool(bool),
    Text(String),
}

impl BatchMetricValue {
    fn to_json_literal(&self) -> String {
        match self {
            Self::Int(v) => v.to_string(),
            Self::Usize(v) => v.to_string(),
            Self::Float(v) => format_json_f64(*v),
            Self::Bool(v) => v.to_string(),
            Self::Text(s) => format!("\"{}\"", json_escape(s)),
        }
    }
}

/// Deterministic structured summary record for batch OSABT runs (`BTreeMap`-ordered keys).
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct BatchRunSummary {
    pub schema_version: String,
    pub tool: String,
    pub dataset_label: String,
    pub record_count: usize,
    pub metrics: BTreeMap<String, BatchMetricValue>,
    pub notes: Vec<String>,
}

impl BatchRunSummary {
    /// Creates a new reproducible batch summary envelope.
    pub fn new(
        tool: impl Into<String>,
        dataset_label: impl Into<String>,
        record_count: usize,
    ) -> Self {
        Self {
            schema_version: String::from("osabt-batch-summary/v1"),
            tool: tool.into(),
            dataset_label: dataset_label.into(),
            record_count,
            metrics: BTreeMap::new(),
            notes: Vec::new(),
        }
    }

    /// Inserts or replaces a named scalar metric (sorted deterministically by key).
    pub fn with_metric(mut self, key: impl Into<String>, value: BatchMetricValue) -> Self {
        self.metrics.insert(key.into(), value);
        self
    }

    /// Appends a diagnostic or provenance note.
    pub fn with_note(mut self, note: impl Into<String>) -> Self {
        self.notes.push(note.into());
        self
    }

    /// Serializes the summary to deterministic pretty-printed JSON.
    pub fn to_json(&self) -> String {
        let mut out = String::with_capacity(512);
        let _ = writeln!(out, "{{");
        let _ = writeln!(
            out,
            "  \"schema_version\": \"{}\",",
            json_escape(&self.schema_version)
        );
        let _ = writeln!(out, "  \"tool\": \"{}\",", json_escape(&self.tool));
        let _ = writeln!(
            out,
            "  \"dataset_label\": \"{}\",",
            json_escape(&self.dataset_label)
        );
        let _ = writeln!(out, "  \"record_count\": {},", self.record_count);
        let _ = writeln!(out, "  \"metrics\": {{");
        let metric_len = self.metrics.len();
        for (idx, (k, v)) in self.metrics.iter().enumerate() {
            let comma = if idx + 1 < metric_len { "," } else { "" };
            let _ = writeln!(
                out,
                "    \"{}\": {}{}",
                json_escape(k),
                v.to_json_literal(),
                comma
            );
        }
        let _ = writeln!(out, "  }},");
        let _ = writeln!(out, "  \"notes\": [");
        let note_len = self.notes.len();
        for (idx, note) in self.notes.iter().enumerate() {
            let comma = if idx + 1 < note_len { "," } else { "" };
            let _ = writeln!(out, "    \"{}\"{}", json_escape(note), comma);
        }
        let _ = writeln!(out, "  ]");
        let _ = writeln!(out, "}}");
        out
    }
}

/// Exports a reproducible structured JSON summary for a batch statistical run.
pub fn export_statistical_summary_json(
    tool: &str,
    dataset_label: &str,
    record_count: usize,
    metrics: &[(&str, f64)],
    notes: &[String],
) -> String {
    let mut summary = BatchRunSummary::new(tool, dataset_label, record_count);
    for &(k, v) in metrics {
        summary = summary.with_metric(k, BatchMetricValue::Float(v));
    }
    for n in notes {
        summary = summary.with_note(n.clone());
    }
    summary.to_json()
}

/// Exports a reproducible structured JSON audit summary for a Darwin Core biodiversity dataset.
pub fn export_biodiversity_summary_json(dataset: &DwcDataset) -> String {
    let s = dataset.summary();
    let mut issue_counts: BTreeMap<&'static str, usize> = BTreeMap::new();
    for iss in &dataset.issues {
        *issue_counts.entry(iss.code.as_str()).or_insert(0) += 1;
    }

    let mut out = String::with_capacity(1024);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-dwc-summary/v1\",");
    let _ = writeln!(out, "  \"tool\": \"dwc\",");
    let _ = writeln!(
        out,
        "  \"dataset_name\": \"{}\",",
        json_escape(&dataset.dataset_name)
    );
    let _ = writeln!(out, "  \"total_records\": {},", s.total_records);
    let _ = writeln!(out, "  \"clean_records\": {},", s.clean_records);
    let _ = writeln!(
        out,
        "  \"records_with_warnings\": {},",
        s.records_with_warnings
    );
    let _ = writeln!(out, "  \"records_with_errors\": {},", s.records_with_errors);
    let _ = writeln!(
        out,
        "  \"georeferenced_records\": {},",
        s.georeferenced_records
    );
    let _ = writeln!(out, "  \"auto_fixed_count\": {},", s.auto_fixed_count);
    let _ = writeln!(out, "  \"unique_taxa\": {},", s.unique_taxa);
    let _ = writeln!(out, "  \"synonyms_resolved\": {},", s.synonyms_resolved);
    let _ = writeln!(out, "  \"issue_breakdown\": {{");
    let n_codes = issue_counts.len();
    for (idx, (code, count)) in issue_counts.iter().enumerate() {
        let comma = if idx + 1 < n_codes { "," } else { "" };
        let _ = writeln!(out, "    \"{}\": {}{}", json_escape(code), count, comma);
    }
    let _ = writeln!(out, "  }}");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for a batch CRISPR guide scan & `CFD` run.
pub fn export_crispr_summary_json(
    dataset_label: &str,
    nuclease: CrisprNuclease,
    target_len_bp: usize,
    guides: &[CrisprGuideCandidate],
    max_guides: usize,
) -> String {
    let mut ranked: Vec<&CrisprGuideCandidate> = guides.iter().collect();
    ranked.sort_by(|a, b| {
        b.composite_score
            .total_cmp(&a.composite_score)
            .then_with(|| a.guide_id.cmp(&b.guide_id))
    });

    let zero_offtarget = guides.iter().filter(|g| g.off_target_count == 0).count();
    let cbe_clean = guides
        .iter()
        .filter(|g| g.base_edit.cbe_clean_single_edit)
        .count();
    let abe_clean = guides
        .iter()
        .filter(|g| g.base_edit.abe_clean_single_edit)
        .count();
    let top_n: Vec<&CrisprGuideCandidate> = ranked.into_iter().take(max_guides.max(1)).collect();

    let mut out = String::with_capacity(1024);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-crispr-summary/v1\",");
    let _ = writeln!(out, "  \"tool\": \"crispr\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(
        out,
        "  \"nuclease\": \"{}\",",
        json_escape(nuclease.label())
    );
    let _ = writeln!(out, "  \"target_len_bp\": {},", target_len_bp);
    let _ = writeln!(out, "  \"candidate_count\": {},", guides.len());
    let _ = writeln!(out, "  \"zero_offtarget_count\": {},", zero_offtarget);
    let _ = writeln!(out, "  \"cbe_clean_count\": {},", cbe_clean);
    let _ = writeln!(out, "  \"abe_clean_count\": {},", abe_clean);
    let _ = writeln!(out, "  \"top_guides\": [");
    let count = top_n.len();
    for (idx, g) in top_n.iter().enumerate() {
        let comma = if idx + 1 < count { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"guide_id\": \"{}\", \"strand\": \"{}\", \"cut_site_1idx\": {}, \"spacer_seq\": \"{}\", \"pam_seq\": \"{}\", \"gc_percent\": {}, \"on_target_score\": {}, \"cfd_specificity_score\": {}, \"off_target_count\": {}, \"composite_score\": {}}}{}",
            json_escape(&g.guide_id),
            g.strand,
            g.cut_site_1idx,
            json_escape(&g.spacer_seq),
            json_escape(&g.pam_seq),
            format_json_f64(g.gc_percent),
            format_json_f64(g.on_target_score),
            format_json_f64(g.cfd_specificity_score),
            g.off_target_count,
            format_json_f64(g.composite_score),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for an eDNA community diversity report.
pub fn export_edna_diversity_summary_json(
    dataset_label: &str,
    report: &CommunityDiversityReport,
) -> String {
    let mut out = String::with_capacity(1024);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-edna-diversity/v1\",");
    let _ = writeln!(out, "  \"tool\": \"edna\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(out, "  \"clean_asv_count\": {},", report.clean_asv_count);
    let _ = writeln!(out, "  \"samples\": [");
    let n = report.alpha.len();
    for (idx, s) in report.alpha.iter().enumerate() {
        let comma = if idx + 1 < n { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"sample_name\": \"{}\", \"total_reads_n\": {}, \"observed_richness_q0\": {}, \"chao1_asymptotic\": {}, \"hill_shannon_q1\": {}, \"hill_simpson_q2\": {}, \"hurlbert_pie\": {}, \"sample_coverage\": {}}}{}",
            json_escape(&s.sample_name),
            s.total_reads_n,
            s.observed_richness_q0,
            format_json_f64(s.chao1_asymptotic),
            format_json_f64(s.hill_shannon_q1),
            format_json_f64(s.hill_simpson_q2),
            format_json_f64(s.hurlbert_pie),
            format_json_f64(s.sample_coverage),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for a PopGen FASTA diversity report.
pub fn export_popgen_summary_json(dataset_label: &str, report: &PopGenFastaReport) -> String {
    let g = &report.global_metrics;
    BatchRunSummary::new("popgen", dataset_label, report.total_sequences)
        .with_metric(
            "alignment_len_bp",
            BatchMetricValue::Usize(report.alignment_len_bp),
        )
        .with_metric(
            "population_count",
            BatchMetricValue::Usize(report.populations.len()),
        )
        .with_metric(
            "num_haplotypes",
            BatchMetricValue::Usize(g.num_haplotypes),
        )
        .with_metric(
            "haplotype_diversity_hd",
            BatchMetricValue::Float(g.haplotype_diversity_hd),
        )
        .with_metric(
            "segregating_sites_s",
            BatchMetricValue::Usize(g.segregating_sites_s),
        )
        .with_metric(
            "nucleotide_diversity_pi",
            BatchMetricValue::Float(g.nucleotide_diversity_pi),
        )
        .with_metric(
            "watterson_theta_w",
            BatchMetricValue::Float(g.watterson_theta_w),
        )
        .with_metric("tajima_d", BatchMetricValue::Float(g.tajima_d))
        .with_metric(
            "tajima_d_pvalue",
            BatchMetricValue::Float(g.tajima_d_pvalue),
        )
        .to_json()
}

/// Exports a reproducible structured JSON summary for a Farquhar–von Caemmerer–Berry `A-Ci` fit.
pub fn export_flux_aci_summary_json(
    dataset_label: &str,
    pts: &[LeafAciPoint],
    fit: &FvcbAciFit,
) -> String {
    let mut rubisco_count = 0usize;
    let mut rubp_count = 0usize;
    let mut tpu_count = 0usize;
    for st in &fit.limiting_states {
        match st {
            FvcbLimitationState::RubiscoWc => rubisco_count += 1,
            FvcbLimitationState::RuBpRegenWj => rubp_count += 1,
            FvcbLimitationState::TriosePhosphateWp => tpu_count += 1,
        }
    }

    let mut out = String::with_capacity(768);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-flux-aci/v1\",");
    let _ = writeln!(out, "  \"tool\": \"flux\",");
    let _ = writeln!(out, "  \"subcommand\": \"aci\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(out, "  \"point_count\": {},", pts.len());
    let _ = writeln!(out, "  \"vcmax_umol_m2_s\": {},", format_json_f64(fit.vcmax));
    let _ = writeln!(out, "  \"jmax_umol_m2_s\": {},", format_json_f64(fit.jmax));
    let _ = writeln!(out, "  \"tpu_umol_m2_s\": {},", format_json_f64(fit.tpu));
    let _ = writeln!(out, "  \"rd_umol_m2_s\": {},", format_json_f64(fit.rd));
    let _ = writeln!(
        out,
        "  \"jmax_to_vcmax_ratio\": {},",
        format_json_f64(fit.jmax_to_vcmax_ratio)
    );
    let _ = writeln!(out, "  \"rmse\": {},", format_json_f64(fit.rmse));
    let _ = writeln!(out, "  \"r_squared\": {},", format_json_f64(fit.r_squared));
    let _ = writeln!(out, "  \"limiting_regime_counts\": {{");
    let _ = writeln!(out, "    \"rubisco_wc\": {},", rubisco_count);
    let _ = writeln!(out, "    \"rubp_regen_wj\": {},", rubp_count);
    let _ = writeln!(out, "    \"tpu_wp\": {}", tpu_count);
    let _ = writeln!(out, "  }}");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for an Odum (1956) diel stream metabolism fit.
pub fn export_flux_stream_summary_json(
    dataset_label: &str,
    pts: &[StreamDoPoint],
    report: &StreamMetabolismReport,
) -> String {
    BatchRunSummary::new("flux-stream", dataset_label, pts.len())
        .with_metric(
            "gpp_g_o2_m2_d",
            BatchMetricValue::Float(report.gpp_g_o2_m2_d),
        )
        .with_metric("er_g_o2_m2_d", BatchMetricValue::Float(report.er_g_o2_m2_d))
        .with_metric(
            "nep_g_o2_m2_d",
            BatchMetricValue::Float(report.nep_g_o2_m2_d),
        )
        .with_metric("p_to_r_ratio", BatchMetricValue::Float(report.p_to_r_ratio))
        .with_metric(
            "k600_per_day",
            BatchMetricValue::Float(report.k600_per_day),
        )
        .with_metric(
            "do_rmse_mg_l",
            BatchMetricValue::Float(report.do_rmse_mg_l),
        )
        .with_metric(
            "trophic_state",
            BatchMetricValue::Text(report.trophic_state.clone()),
        )
        .to_json()
}

/// Exports a reproducible structured JSON summary for global 2D reversible enzyme inhibition models.
pub fn export_kinetics_inhibit_summary_json(
    dataset_label: &str,
    point_count: usize,
    fits: &[GlobalInhibitionFit],
) -> String {
    let best = fits.first();
    let best_mech = best.map(|b| b.mechanism.label()).unwrap_or("None");
    let best_ki = best.map(|b| b.ki_nm).unwrap_or(f64::NAN);
    let best_vmax = best.map(|b| b.vmax).unwrap_or(f64::NAN);
    let best_km = best.map(|b| b.km_um).unwrap_or(f64::NAN);
    let best_r2 = best.map(|b| b.r_squared).unwrap_or(f64::NAN);

    let mut out = String::with_capacity(1024);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-kinetics-inhibit/v1\",");
    let _ = writeln!(out, "  \"tool\": \"kinetics\",");
    let _ = writeln!(out, "  \"subcommand\": \"inhibit\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(out, "  \"point_count\": {},", point_count);
    let _ = writeln!(out, "  \"best_mechanism\": \"{}\",", json_escape(best_mech));
    let _ = writeln!(out, "  \"best_ki_nm\": {},", format_json_f64(best_ki));
    let _ = writeln!(out, "  \"best_vmax\": {},", format_json_f64(best_vmax));
    let _ = writeln!(out, "  \"best_km_um\": {},", format_json_f64(best_km));
    let _ = writeln!(out, "  \"best_r_squared\": {},", format_json_f64(best_r2));
    let _ = writeln!(out, "  \"models\": [");
    let n = fits.len();
    for (idx, f) in fits.iter().enumerate() {
        let comma = if idx + 1 < n { "," } else { "" };
        let alpha = f.alpha_factor.map(format_json_f64).unwrap_or_else(|| String::from("null"));
        let ki_p = f.ki_prime_nm.map(format_json_f64).unwrap_or_else(|| String::from("null"));
        let _ = writeln!(
            out,
            "    {{\"mechanism\": \"{}\", \"num_params_k\": {}, \"vmax\": {}, \"km_um\": {}, \"ki_nm\": {}, \"alpha_factor\": {}, \"ki_prime_nm\": {}, \"r_squared\": {}, \"aicc\": {}, \"delta_aicc\": {}, \"akaike_weight\": {}}}{}",
            json_escape(f.mechanism.label()),
            f.num_params_k,
            format_json_f64(f.vmax),
            format_json_f64(f.km_um),
            format_json_f64(f.ki_nm),
            alpha,
            ki_p,
            format_json_f64(f.r_squared),
            format_json_f64(f.aicc),
            format_json_f64(f.delta_aicc),
            format_json_f64(f.akaike_weight),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for a Morrison (1969) tight-binding quadratic fit.
pub fn export_kinetics_morrison_summary_json(
    dataset_label: &str,
    point_count: usize,
    fit: &MorrisonTightBindingFit,
) -> String {
    BatchRunSummary::new("kinetics-morrison", dataset_label, point_count)
        .with_metric("v0_unhibited", BatchMetricValue::Float(fit.v0_unhibited))
        .with_metric(
            "active_enzyme_et_nm",
            BatchMetricValue::Float(fit.active_enzyme_et_nm),
        )
        .with_metric("ki_app_nm", BatchMetricValue::Float(fit.ki_app_nm))
        .with_metric(
            "intrinsic_ki_nm",
            BatchMetricValue::Float(fit.intrinsic_ki_nm.unwrap_or(f64::NAN)),
        )
        .with_metric(
            "fractional_active_enzyme",
            BatchMetricValue::Float(fit.fractional_active_enzyme.unwrap_or(f64::NAN)),
        )
        .with_metric("sse", BatchMetricValue::Float(fit.sse))
        .with_metric("r_squared", BatchMetricValue::Float(fit.r_squared))
        .to_json()
}

/// Exports a reproducible structured JSON summary for Kaplan–Meier survival strata and Mantel log-rank test.
pub fn export_survival_km_summary_json(
    dataset_label: &str,
    curves: &[KaplanMeierCurve],
    log_rank: Option<&LogRankTestResult>,
) -> String {
    let total_n: usize = curves.iter().map(|c| c.total_n).sum();
    let total_events: usize = curves.iter().map(|c| c.total_events).sum();

    let mut out = String::with_capacity(1024);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-survival-km/v1\",");
    let _ = writeln!(out, "  \"tool\": \"survival\",");
    let _ = writeln!(out, "  \"subcommand\": \"km\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(out, "  \"total_n\": {},", total_n);
    let _ = writeln!(out, "  \"total_events\": {},", total_events);
    let _ = writeln!(out, "  \"strata\": [");
    let n_strata = curves.len();
    for (idx, c) in curves.iter().enumerate() {
        let comma = if idx + 1 < n_strata { "," } else { "" };
        let med = c
            .median_survival_time
            .map(format_json_f64)
            .unwrap_or_else(|| String::from("null"));
        let fin = c.steps.last().map(|s| s.survival_s).unwrap_or(1.0);
        let _ = writeln!(
            out,
            "    {{\"group\": \"{}\", \"total_n\": {}, \"total_events\": {}, \"median_survival_time\": {}, \"final_survival_s\": {}}}{}",
            json_escape(&c.group),
            c.total_n,
            c.total_events,
            med,
            format_json_f64(fin),
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    if let Some(lr) = log_rank {
        let _ = writeln!(out, "  \"log_rank\": {{");
        let _ = writeln!(out, "    \"group_a\": \"{}\",", json_escape(&lr.group_a));
        let _ = writeln!(out, "    \"group_b\": \"{}\",", json_escape(&lr.group_b));
        let _ = writeln!(out, "    \"chi_square\": {},", format_json_f64(lr.chi_square));
        let _ = writeln!(out, "    \"p_value\": {}", format_json_f64(lr.p_value));
        let _ = writeln!(out, "  }}");
    } else {
        let _ = writeln!(out, "  \"log_rank\": null");
    }
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for a Finney Probit or Binomial Logit `LC50` fit.
pub fn export_survival_lc50_summary_json(
    dataset_label: &str,
    point_count: usize,
    report: &EcotoxLc50Report,
) -> String {
    BatchRunSummary::new("survival-lc50", dataset_label, point_count)
        .with_metric("link", BatchMetricValue::Text(String::from(report.link.label())))
        .with_metric(
            "intercept_alpha",
            BatchMetricValue::Float(report.intercept_alpha),
        )
        .with_metric("slope_beta", BatchMetricValue::Float(report.slope_beta))
        .with_metric("lc10", BatchMetricValue::Float(report.lc10))
        .with_metric("lc50", BatchMetricValue::Float(report.lc50))
        .with_metric("lc50_ci95_lo", BatchMetricValue::Float(report.lc50_ci95.0))
        .with_metric("lc50_ci95_hi", BatchMetricValue::Float(report.lc50_ci95.1))
        .with_metric("lc90", BatchMetricValue::Float(report.lc90))
        .with_metric(
            "log_likelihood",
            BatchMetricValue::Float(report.log_likelihood),
        )
        .with_metric(
            "pearson_chi2",
            BatchMetricValue::Float(report.pearson_chi2),
        )
        .to_json()
}

/// Exports a reproducible structured JSON summary for a Cori et al. (2013) `R_t` renewal run (`osabt epi rt`).
pub fn export_epi_rt_summary_json(
    dataset_label: &str,
    config: &CoriRtConfig,
    points: &[RtEstimatePoint],
) -> String {
    let valid: Vec<&RtEstimatePoint> = points.iter().filter(|p| p.rt_mean.is_some()).collect();
    let peak_rt = valid
        .iter()
        .filter_map(|p| p.rt_mean)
        .fold(f64::NAN, |acc, v| if acc.is_nan() { v } else { acc.max(v) });
    let latest_rt = valid.last().and_then(|p| p.rt_mean);
    let latest_prob_gt_1 = valid.last().and_then(|p| p.prob_rt_gt_1);
    let days_high_growth = valid
        .iter()
        .filter(|p| p.prob_rt_gt_1.map_or(false, |pr| pr >= 0.95))
        .count();

    let fmt_opt_f64 = |v: Option<f64>| match v {
        Some(x) => format_json_f64(x),
        None => String::from("null"),
    };

    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-epi-rt/v1\",");
    let _ = writeln!(out, "  \"tool\": \"epi-rt\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(out, "  \"day_count\": {},", points.len());
    let _ = writeln!(out, "  \"estimated_day_count\": {},", valid.len());
    let _ = writeln!(
        out,
        "  \"serial_interval_mean_days\": {},",
        format_json_f64(config.serial_interval_mean)
    );
    let _ = writeln!(
        out,
        "  \"serial_interval_sd_days\": {},",
        format_json_f64(config.serial_interval_sd)
    );
    let _ = writeln!(out, "  \"window_days\": {},", config.window_days);
    let _ = writeln!(out, "  \"peak_rt_mean\": {},", format_json_f64(peak_rt));
    let _ = writeln!(out, "  \"latest_rt_mean\": {},", fmt_opt_f64(latest_rt));
    let _ = writeln!(
        out,
        "  \"latest_prob_rt_gt_1\": {},",
        fmt_opt_f64(latest_prob_gt_1)
    );
    let _ = writeln!(out, "  \"days_prob_rt_gt_1_ge_95pct\": {},", days_high_growth);
    let _ = writeln!(out, "  \"series\": [");
    for (idx, p) in points.iter().enumerate() {
        let comma = if idx + 1 < points.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"day\": {}, \"incidence\": {}, \"lambda_t\": {}, \"rt_mean\": {}, \"rt_median\": {}, \"ci95_low\": {}, \"ci95_high\": {}, \"prob_rt_gt_1\": {}}}{}",
            p.day_index + 1,
            format_json_f64(p.incidence),
            format_json_f64(p.total_infectiousness_lambda),
            fmt_opt_f64(p.rt_mean),
            fmt_opt_f64(p.rt_median),
            fmt_opt_f64(p.ci95_low),
            fmt_opt_f64(p.ci95_high),
            fmt_opt_f64(p.prob_rt_gt_1),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for an RK4 `SIR`/`SEIR` sweep (`osabt epi seir`).
pub fn export_epi_seir_summary_json(
    dataset_label: &str,
    params: &SeirParams,
    sim: &SeirSimulationResult,
) -> String {
    let model_kind = if params.incubation_days > 0.0 {
        "SEIR"
    } else {
        "SIR"
    };
    let mut summary = BatchRunSummary::new("epi-seir", dataset_label, sim.trajectory.len())
        .with_metric("model", BatchMetricValue::Text(String::from(model_kind)))
        .with_metric("population", BatchMetricValue::Float(params.population))
        .with_metric("r0", BatchMetricValue::Float(params.r0))
        .with_metric(
            "incubation_days",
            BatchMetricValue::Float(params.incubation_days),
        )
        .with_metric(
            "infectious_days",
            BatchMetricValue::Float(params.infectious_days),
        )
        .with_metric(
            "initial_immune_fraction",
            BatchMetricValue::Float(params.initial_immune_fraction),
        )
        .with_metric(
            "herd_immunity_threshold",
            BatchMetricValue::Float(sim.herd_immunity_threshold),
        )
        .with_metric(
            "initial_effective_re",
            BatchMetricValue::Float(sim.initial_effective_re),
        )
        .with_metric(
            "peak_infectious",
            BatchMetricValue::Float(sim.peak_infectious),
        )
        .with_metric("peak_day", BatchMetricValue::Float(sim.peak_day))
        .with_metric(
            "final_attack_fraction",
            BatchMetricValue::Float(sim.final_attack_fraction),
        )
        .with_metric(
            "total_infected_persons",
            BatchMetricValue::Float(sim.total_infected_persons),
        )
        .with_metric(
            "npi_reduction_fraction",
            BatchMetricValue::Float(params.npi_reduction_fraction),
        );
    if let Some(npi_day) = params.npi_start_day {
        summary = summary.with_metric("npi_start_day", BatchMetricValue::Float(npi_day));
    }
    summary.to_json()
}

/// Exports a reproducible structured JSON summary for Bayesian diagnostic & Rogan–Gladen analysis (`osabt epi bayes`).
pub fn export_epi_bayes_summary_json(
    dataset_label: &str,
    step: &DiagnosticStepResult,
    rogan_gladen: Option<&RoganGladenResult>,
) -> String {
    let mut summary = BatchRunSummary::new("epi-bayes", dataset_label, 1)
        .with_metric(
            "observed_positive",
            BatchMetricValue::Bool(step.observed_positive),
        )
        .with_metric("pre_test_prob", BatchMetricValue::Float(step.pre_test_prob))
        .with_metric(
            "post_test_prob",
            BatchMetricValue::Float(step.post_test_prob),
        )
        .with_metric("lr_plus", BatchMetricValue::Float(step.lr_plus))
        .with_metric("lr_minus", BatchMetricValue::Float(step.lr_minus))
        .with_metric("youden_j", BatchMetricValue::Float(step.youden_j))
        .with_metric("stage_ppv", BatchMetricValue::Float(step.stage_ppv))
        .with_metric("stage_npv", BatchMetricValue::Float(step.stage_npv));
    if let Some(rg) = rogan_gladen {
        summary = summary
            .with_metric(
                "rg_positive_count",
                BatchMetricValue::Usize(rg.positive_count),
            )
            .with_metric("rg_sample_size", BatchMetricValue::Usize(rg.sample_size))
            .with_metric(
                "rg_apparent_prevalence",
                BatchMetricValue::Float(rg.apparent_prevalence),
            )
            .with_metric(
                "rg_true_prevalence",
                BatchMetricValue::Float(rg.true_prevalence),
            )
            .with_metric(
                "rg_true_ci95_lo",
                BatchMetricValue::Float(rg.true_ci95_clamped.0),
            )
            .with_metric(
                "rg_true_ci95_hi",
                BatchMetricValue::Float(rg.true_ci95_clamped.1),
            );
    }
    summary.to_json()
}

/// Exports a reproducible structured JSON summary for epidemiological study-power calculations (`osabt epi power`).
pub fn export_epi_power_summary_json(dataset_label: &str, plan: &StudyPowerPlan) -> String {
    let mut summary = BatchRunSummary::new("epi-power", dataset_label, plan.power_curve.len())
        .with_metric("design", BatchMetricValue::Text(String::from(plan.kind.title())))
        .with_metric(
            "effect_label",
            BatchMetricValue::Text(plan.effect_label.clone()),
        )
        .with_metric("p_group_0", BatchMetricValue::Float(plan.p_group_0))
        .with_metric("p_group_1", BatchMetricValue::Float(plan.p_group_1))
        .with_metric(
            "allocation_ratio_k",
            BatchMetricValue::Float(plan.allocation_ratio_k),
        )
        .with_metric(
            "alpha_two_sided",
            BatchMetricValue::Float(plan.alpha_two_sided),
        )
        .with_metric("target_power", BatchMetricValue::Float(plan.target_power))
        .with_metric(
            "n1_uncorrected",
            BatchMetricValue::Usize(plan.n1_uncorrected),
        )
        .with_metric(
            "n0_uncorrected",
            BatchMetricValue::Usize(plan.n0_uncorrected),
        )
        .with_metric("n1_fleiss_cc", BatchMetricValue::Usize(plan.n1_fleiss_cc))
        .with_metric("n0_fleiss_cc", BatchMetricValue::Usize(plan.n0_fleiss_cc))
        .with_metric(
            "total_fleiss_cc",
            BatchMetricValue::Usize(plan.total_fleiss_cc),
        );
    if let Some(swabs) = plan.total_ari_swabs_needed {
        summary = summary.with_metric("total_ari_swabs_needed", BatchMetricValue::Usize(swabs));
    }
    summary.to_json()
}

/// Exports a reproducible structured JSON summary for MacKenzie et al. (2002) occupancy modeling (`osabt wildlife occupancy`).
pub fn export_wildlife_occupancy_summary_json(
    dataset_label: &str,
    report: &OccupancySuiteReport,
) -> String {
    let best_label = report
        .models
        .get(report.best_model_index)
        .map_or("unknown", |m| m.model.label());
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-wildlife-occupancy/v1\",");
    let _ = writeln!(out, "  \"tool\": \"wildlife-occupancy\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(out, "  \"num_sites\": {},", report.num_sites);
    let _ = writeln!(out, "  \"max_occasions\": {},", report.max_occasions);
    let _ = writeln!(
        out,
        "  \"naive_occupied_sites\": {},",
        report.naive_occupied_sites
    );
    let _ = writeln!(
        out,
        "  \"naive_occupancy\": {},",
        format_json_f64(report.naive_occupancy)
    );
    let _ = writeln!(
        out,
        "  \"finite_sample_occupied_est\": {},",
        format_json_f64(report.finite_sample_occupied_est)
    );
    let _ = writeln!(out, "  \"best_model\": \"{}\",", json_escape(best_label));
    let _ = writeln!(out, "  \"models\": [");
    for (idx, m) in report.models.iter().enumerate() {
        let comma = if idx + 1 < report.models.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"model\": \"{}\", \"psi_hat\": {}, \"psi_se\": {}, \"psi_ci95_lo\": {}, \"psi_ci95_hi\": {}, \"p_hat\": {}, \"p_se\": {}, \"p_ci95_lo\": {}, \"p_ci95_hi\": {}, \"covariate_logit_slope\": {}, \"log_likelihood\": {}, \"aicc\": {}, \"delta_aicc\": {}, \"akaike_weight\": {}}}{}",
            json_escape(m.model.label()),
            format_json_f64(m.psi_hat),
            format_json_f64(m.psi_se),
            format_json_f64(m.psi_ci95.0),
            format_json_f64(m.psi_ci95.1),
            format_json_f64(m.p_hat),
            format_json_f64(m.p_se),
            format_json_f64(m.p_ci95.0),
            format_json_f64(m.p_ci95.1),
            format_json_f64(m.covariate_logit_slope),
            format_json_f64(m.log_likelihood),
            format_json_f64(m.aicc),
            format_json_f64(m.delta_aicc),
            format_json_f64(m.akaike_weight),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

fn format_closed_est_json(est: &ClosedPopulationEstimate) -> String {
    format!(
        "{{\"model_name\": \"{}\", \"n_hat\": {}, \"se\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"mean_capture_p\": {}}}",
        json_escape(&est.model_name),
        format_json_f64(est.n_hat),
        format_json_f64(est.se),
        format_json_f64(est.ci95.0),
        format_json_f64(est.ci95.1),
        format_json_f64(est.mean_capture_p),
    )
}

/// Exports a reproducible structured JSON summary for mark-recapture (`Chapman–Petersen`, `M0/Mt/Chao Mh/Schnabel`, `CJS`) (`osabt wildlife markrecap`).
pub fn export_wildlife_markrecap_summary_json(
    dataset_label: &str,
    chapman: Option<&ChapmanPetersenEstimate>,
    closed: Option<&ClosedCaptureSuiteReport>,
    cjs: Option<&CjsSurvivalReport>,
) -> String {
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-wildlife-markrecap/v1\",");
    let _ = writeln!(out, "  \"tool\": \"wildlife-markrecap\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    if let Some(cp) = chapman {
        let _ = writeln!(
            out,
            "  \"chapman_petersen\": {{\"marked_sample_1\": {}, \"captured_sample_2\": {}, \"recaptured_r\": {}, \"distinct_observed_mt1\": {}, \"chapman_n_hat\": {}, \"seber_se\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}}},",
            cp.marked_sample_1,
            cp.captured_sample_2,
            cp.recaptured_r,
            cp.distinct_observed_mt1,
            format_json_f64(cp.chapman_n_hat),
            format_json_f64(cp.seber_se),
            format_json_f64(cp.ci95.0),
            format_json_f64(cp.ci95.1),
        );
    } else {
        let _ = writeln!(out, "  \"chapman_petersen\": null,");
    }
    if let Some(cl) = closed {
        let _ = writeln!(out, "  \"closed_capture\": {{");
        let _ = writeln!(
            out,
            "    \"distinct_individuals_mt1\": {},",
            cl.distinct_individuals_mt1
        );
        let _ = writeln!(out, "    \"occasions_k\": {},", cl.occasions_k);
        let _ = writeln!(out, "    \"total_captures\": {},", cl.total_captures);
        let _ = writeln!(
            out,
            "    \"m0\": {},",
            format_closed_est_json(&cl.m0_equal_catchability)
        );
        let _ = writeln!(
            out,
            "    \"mt\": {},",
            format_closed_est_json(&cl.mt_darroch_time_varying)
        );
        let _ = writeln!(
            out,
            "    \"mh_chao\": {},",
            format_closed_est_json(&cl.mh_chao1987_heterogeneity)
        );
        let _ = writeln!(
            out,
            "    \"schnabel\": {}",
            format_closed_est_json(&cl.schnabel_multicensus)
        );
        let _ = writeln!(out, "  }},");
    } else {
        let _ = writeln!(out, "  \"closed_capture\": null,");
    }
    if let Some(c) = cjs {
        let _ = writeln!(
            out,
            "  \"cjs_survival\": {{\"occasions_k\": {}, \"total_releases\": {}, \"total_recaptures\": {}, \"phi_hat\": {}, \"phi_se\": {}, \"phi_ci95_lo\": {}, \"phi_ci95_hi\": {}, \"p_hat\": {}, \"p_se\": {}, \"p_ci95_lo\": {}, \"p_ci95_hi\": {}, \"log_likelihood\": {}, \"aicc\": {}}}",
            c.occasions_k,
            c.total_releases,
            c.total_recaptures,
            format_json_f64(c.phi_hat),
            format_json_f64(c.phi_se),
            format_json_f64(c.phi_ci95.0),
            format_json_f64(c.phi_ci95.1),
            format_json_f64(c.p_hat),
            format_json_f64(c.p_se),
            format_json_f64(c.p_ci95.0),
            format_json_f64(c.p_ci95.1),
            format_json_f64(c.log_likelihood),
            format_json_f64(c.aicc),
        );
    } else {
        let _ = writeln!(out, "  \"cjs_survival\": null");
    }
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for MacKenzie & Royle (2005) survey-effort planning (`osabt wildlife plan`).
pub fn export_wildlife_plan_summary_json(
    dataset_label: &str,
    cost_ratio: f64,
    plan: &OccupancySurveyPlan,
) -> String {
    BatchRunSummary::new("wildlife-plan", dataset_label, plan.total_survey_visits)
        .with_metric("assumed_psi", BatchMetricValue::Float(plan.assumed_psi))
        .with_metric("assumed_p", BatchMetricValue::Float(plan.assumed_p))
        .with_metric(
            "target_false_absence_alpha",
            BatchMetricValue::Float(plan.target_false_absence_alpha),
        )
        .with_metric("cost_ratio", BatchMetricValue::Float(cost_ratio))
        .with_metric(
            "min_visits_k_min",
            BatchMetricValue::Usize(plan.min_visits_for_presence_certainty),
        )
        .with_metric(
            "cumulative_detection_at_k_min",
            BatchMetricValue::Float(plan.cumulative_detection_at_k_min),
        )
        .with_metric(
            "optimal_k_for_precision",
            BatchMetricValue::Usize(plan.optimal_k_for_precision),
        )
        .with_metric(
            "required_sites_for_target_se",
            BatchMetricValue::Usize(plan.required_sites_for_target_se),
        )
        .with_metric(
            "achieved_psi_se",
            BatchMetricValue::Float(plan.achieved_psi_se),
        )
        .with_metric(
            "total_survey_visits",
            BatchMetricValue::Usize(plan.total_survey_visits),
        )
        .to_json()
}

/// Exports a reproducible structured JSON summary for Sebaugh (2011) 4PL dose-response fits (`osabt plate fit`).
pub fn export_plate_fit_summary_json(
    dataset_label: &str,
    fits: &[FourParamLogisticFit],
) -> String {
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-plate-fit/v1\",");
    let _ = writeln!(out, "  \"tool\": \"plate-fit\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(out, "  \"compound_count\": {},", fits.len());
    let _ = writeln!(out, "  \"fits\": [");
    for (idx, f) in fits.iter().enumerate() {
        let comma = if idx + 1 < fits.len() { "," } else { "" };
        let abs_str = match f.absolute_ic50_nm {
            Some(v) => format_json_f64(v),
            None => String::from("null"),
        };
        let _ = writeln!(
            out,
            "    {{\"compound\": \"{}\", \"n_points\": {}, \"bottom\": {}, \"top\": {}, \"log10_ec50\": {}, \"relative_ec50_nm\": {}, \"relative_ec50_ci95_lo_nm\": {}, \"relative_ec50_ci95_hi_nm\": {}, \"absolute_ic50_nm\": {}, \"ec90_nm\": {}, \"hill_slope\": {}, \"hill_se\": {}, \"r_squared\": {}, \"residual_se\": {}}}{}",
            json_escape(&f.compound_name),
            f.n_points,
            format_json_f64(f.bottom),
            format_json_f64(f.top),
            format_json_f64(f.log10_ec50),
            format_json_f64(f.relative_ec50_nm),
            format_json_f64(f.relative_ec50_ci95_nm.0),
            format_json_f64(f.relative_ec50_ci95_nm.1),
            abs_str,
            format_json_f64(f.ec90_nm),
            format_json_f64(f.hill_slope),
            format_json_f64(f.hill_se),
            format_json_f64(f.r_squared),
            format_json_f64(f.residual_se),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for Zhang et al. (1999) microplate QC (`osabt plate qc`).
pub fn export_plate_qc_summary_json(dataset_label: &str, qc: &PlateAssayQc) -> String {
    BatchRunSummary::new("plate-qc", dataset_label, qc.neg_ctrl_n + qc.pos_ctrl_n)
        .with_metric(
            "quality_grade",
            BatchMetricValue::Text(String::from(qc.quality_grade)),
        )
        .with_metric("z_prime_factor", BatchMetricValue::Float(qc.z_prime_factor))
        .with_metric("ssmd", BatchMetricValue::Float(qc.ssmd))
        .with_metric(
            "signal_to_background",
            BatchMetricValue::Float(qc.signal_to_background),
        )
        .with_metric("neg_ctrl_n", BatchMetricValue::Usize(qc.neg_ctrl_n))
        .with_metric("neg_mean", BatchMetricValue::Float(qc.neg_mean))
        .with_metric("neg_sd", BatchMetricValue::Float(qc.neg_sd))
        .with_metric("neg_cv_pct", BatchMetricValue::Float(qc.neg_cv_pct))
        .with_metric("pos_ctrl_n", BatchMetricValue::Usize(qc.pos_ctrl_n))
        .with_metric("pos_mean", BatchMetricValue::Float(qc.pos_mean))
        .with_metric("pos_sd", BatchMetricValue::Float(qc.pos_sd))
        .with_metric("pos_cv_pct", BatchMetricValue::Float(qc.pos_cv_pct))
        .to_json()
}

/// Exports a reproducible structured JSON summary for RT-qPCR relative expression (`osabt qpcr quantify`).
pub fn export_qpcr_quantify_summary_json(
    dataset_label: &str,
    report: &QpcrDatasetAnalysis,
) -> String {
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-qpcr-quantify/v1\",");
    let _ = writeln!(out, "  \"tool\": \"qpcr-quantify\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(
        out,
        "  \"calibrator_group\": \"{}\",",
        json_escape(&report.calibrator_group)
    );
    let refs_json: Vec<String> = report
        .reference_genes_used
        .iter()
        .map(|r| format!("\"{}\"", json_escape(r)))
        .collect();
    let _ = writeln!(out, "  \"reference_genes\": [{}],", refs_json.join(", "));
    let _ = writeln!(
        out,
        "  \"comparison_count\": {},",
        report.group_comparisons.len()
    );
    let _ = writeln!(out, "  \"comparisons\": [");
    for (idx, c) in report.group_comparisons.iter().enumerate() {
        let comma = if idx + 1 < report.group_comparisons.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            out,
            "    {{\"target_gene\": \"{}\", \"treatment_group\": \"{}\", \"calibrator_group\": \"{}\", \"n_treatment_bio\": {}, \"n_calibrator_bio\": {}, \"fold_change_qbase\": {}, \"fold_change_ci95_lo\": {}, \"fold_change_ci95_hi\": {}, \"log2_fold_change\": {}, \"log2_fc_se\": {}, \"pfaffl_ratio\": {}, \"livak_ratio\": {}, \"welch_t_stat\": {}, \"p_value_two_sided\": {}}}{}",
            json_escape(&c.target_gene),
            json_escape(&c.treatment_group),
            json_escape(&c.calibrator_group),
            c.n_treatment_bio,
            c.n_calibrator_bio,
            format_json_f64(c.fold_change_qbase),
            format_json_f64(c.fold_change_ci95.0),
            format_json_f64(c.fold_change_ci95.1),
            format_json_f64(c.log2_fold_change),
            format_json_f64(c.log2_fc_se),
            format_json_f64(c.pfaffl_ratio),
            format_json_f64(c.livak_ratio),
            format_json_f64(c.welch_t_stat),
            format_json_f64(c.p_value_two_sided),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for qPCR standard curves & geNorm stability (`osabt qpcr efficiency`).
pub fn export_qpcr_efficiency_summary_json(
    dataset_label: &str,
    report: &QpcrDatasetAnalysis,
) -> String {
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-qpcr-efficiency/v1\",");
    let _ = writeln!(out, "  \"tool\": \"qpcr-efficiency\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(out, "  \"standard_curves\": [");
    for (idx, sc) in report.standard_curves.iter().enumerate() {
        let comma = if idx + 1 < report.standard_curves.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            out,
            "    {{\"target_gene\": \"{}\", \"n_points\": {}, \"slope\": {}, \"intercept_cq\": {}, \"r_squared\": {}, \"amplification_factor_e\": {}, \"efficiency_pct\": {}, \"miqe_pass\": {}}}{}",
            json_escape(&sc.target_gene),
            sc.n_points,
            format_json_f64(sc.slope),
            format_json_f64(sc.intercept_cq),
            format_json_f64(sc.r_squared),
            format_json_f64(sc.amplification_factor_e),
            format_json_f64(sc.efficiency_pct),
            sc.miqe_pass,
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    let _ = writeln!(out, "  \"genorm_rankings\": [");
    for (idx, g) in report.genorm_rankings.iter().enumerate() {
        let comma = if idx + 1 < report.genorm_rankings.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            out,
            "    {{\"gene_name\": \"{}\", \"stability_m\": {}, \"stable_pass\": {}}}{}",
            json_escape(&g.gene_name),
            format_json_f64(g.stability_m),
            g.stable_pass,
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for SYBR melt-curve peak calls (`osabt qpcr melt`).
pub fn export_qpcr_melt_summary_json(
    dataset_label: &str,
    dimer_cutoff_c: f64,
    results: &[MeltCurveResult],
) -> String {
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-qpcr-melt/v1\",");
    let _ = writeln!(out, "  \"tool\": \"qpcr-melt\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(
        out,
        "  \"dimer_cutoff_c\": {},",
        format_json_f64(dimer_cutoff_c)
    );
    let _ = writeln!(out, "  \"well_count\": {},", results.len());
    let _ = writeln!(out, "  \"wells\": [");
    for (idx, r) in results.iter().enumerate() {
        let comma = if idx + 1 < results.len() { "," } else { "" };
        let tm_str = match r.primary_tm_c {
            Some(v) => format_json_f64(v),
            None => String::from("null"),
        };
        let dimer_count = r.peaks.iter().filter(|p| p.is_primer_dimer_suspect).count();
        let _ = writeln!(
            out,
            "    {{\"well_id\": \"{}\", \"sample_id\": \"{}\", \"target_gene\": \"{}\", \"primary_tm_c\": {}, \"peak_count\": {}, \"primer_dimer_peak_count\": {}, \"specificity_status\": \"{}\"}}{}",
            json_escape(&r.well_id),
            json_escape(&r.sample_id),
            json_escape(&r.target_gene),
            tm_str,
            r.peaks.len(),
            dimer_count,
            json_escape(r.specificity_status),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for Bustin et al. (2009) MIQE compliance (`osabt qpcr miqe`).
pub fn export_qpcr_miqe_summary_json(
    dataset_label: &str,
    report: &QpcrDatasetAnalysis,
) -> String {
    let pass_count = report
        .miqe_checks
        .iter()
        .filter(|c| c.severity == MiqeFlagSeverity::Pass)
        .count();
    let warn_count = report
        .miqe_checks
        .iter()
        .filter(|c| c.severity == MiqeFlagSeverity::Warning)
        .count();
    let fail_count = report
        .miqe_checks
        .iter()
        .filter(|c| c.severity == MiqeFlagSeverity::Fail)
        .count();
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-qpcr-miqe/v1\",");
    let _ = writeln!(out, "  \"tool\": \"qpcr-miqe\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(out, "  \"pass_count\": {},", pass_count);
    let _ = writeln!(out, "  \"warning_count\": {},", warn_count);
    let _ = writeln!(out, "  \"fail_count\": {},", fail_count);
    let _ = writeln!(out, "  \"checks\": [");
    for (idx, chk) in report.miqe_checks.iter().enumerate() {
        let comma = if idx + 1 < report.miqe_checks.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            out,
            "    {{\"severity\": \"{}\", \"category\": \"{}\", \"subject\": \"{}\", \"detail\": \"{}\"}}{}",
            json_escape(chk.severity.label()),
            json_escape(chk.category),
            json_escape(&chk.subject),
            json_escape(&chk.detail),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Exports a reproducible structured JSON summary for soundscape biodiversity indices (`osabt ecosound indices`).
pub fn export_ecosound_indices_summary_json(
    dataset_label: &str,
    rec: &WavRecording,
    idx: &EcoacousticIndices,
    anthro_band_hz: (f64, f64),
    bio_band_hz: (f64, f64),
) -> String {
    BatchRunSummary::new("ecosound-indices", dataset_label, rec.samples_mono.len())
        .with_metric("recording_title", BatchMetricValue::Text(rec.title.clone()))
        .with_metric(
            "duration_seconds",
            BatchMetricValue::Float(idx.duration_seconds),
        )
        .with_metric(
            "sample_rate_hz",
            BatchMetricValue::Usize(idx.sample_rate_hz as usize),
        )
        .with_metric("channels", BatchMetricValue::Usize(rec.channels as usize))
        .with_metric("anthro_min_hz", BatchMetricValue::Float(anthro_band_hz.0))
        .with_metric("anthro_max_hz", BatchMetricValue::Float(anthro_band_hz.1))
        .with_metric("bio_min_hz", BatchMetricValue::Float(bio_band_hz.0))
        .with_metric("bio_max_hz", BatchMetricValue::Float(bio_band_hz.1))
        .with_metric("aci_total", BatchMetricValue::Float(idx.aci_total))
        .with_metric(
            "aci_per_minute",
            BatchMetricValue::Float(idx.aci_per_minute),
        )
        .with_metric("ndsi", BatchMetricValue::Float(idx.ndsi))
        .with_metric(
            "anthrophony_psd",
            BatchMetricValue::Float(idx.anthrophony_psd),
        )
        .with_metric("biophony_psd", BatchMetricValue::Float(idx.biophony_psd))
        .with_metric(
            "temporal_entropy_ht",
            BatchMetricValue::Float(idx.temporal_entropy_ht),
        )
        .with_metric(
            "spectral_entropy_hf",
            BatchMetricValue::Float(idx.spectral_entropy_hf),
        )
        .with_metric(
            "acoustic_entropy_h",
            BatchMetricValue::Float(idx.acoustic_entropy_h),
        )
        .with_metric("adi_shannon", BatchMetricValue::Float(idx.adi_shannon))
        .with_metric("aei_gini", BatchMetricValue::Float(idx.aei_gini))
        .to_json()
}

/// Exports a reproducible structured JSON summary for bioacoustic call detections (`osabt ecosound slice`).
pub fn export_ecosound_slice_summary_json(
    dataset_label: &str,
    rec: &WavRecording,
    cfg: &CallSlicerConfig,
    events: &[BioacousticCallEvent],
) -> String {
    let mut out = String::with_capacity(2048);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"schema_version\": \"osabt-ecosound-slice/v1\",");
    let _ = writeln!(out, "  \"tool\": \"ecosound-slice\",");
    let _ = writeln!(
        out,
        "  \"dataset_label\": \"{}\",",
        json_escape(dataset_label)
    );
    let _ = writeln!(
        out,
        "  \"recording_title\": \"{}\",",
        json_escape(&rec.title)
    );
    let _ = writeln!(out, "  \"sample_rate_hz\": {},", rec.sample_rate_hz);
    let _ = writeln!(
        out,
        "  \"duration_seconds\": {},",
        format_json_f64(rec.duration_seconds())
    );
    let _ = writeln!(
        out,
        "  \"low_freq_hz\": {},",
        format_json_f64(cfg.low_freq_hz)
    );
    let _ = writeln!(
        out,
        "  \"high_freq_hz\": {},",
        format_json_f64(cfg.high_freq_hz)
    );
    let _ = writeln!(
        out,
        "  \"snr_threshold_db\": {},",
        format_json_f64(cfg.snr_threshold_db)
    );
    let _ = writeln!(out, "  \"event_count\": {},", events.len());
    let _ = writeln!(out, "  \"events\": [");
    for (idx, ev) in events.iter().enumerate() {
        let comma = if idx + 1 < events.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"selection_id\": {}, \"begin_time_s\": {}, \"end_time_s\": {}, \"duration_ms\": {}, \"low_freq_hz\": {}, \"high_freq_hz\": {}, \"peak_freq_hz\": {}, \"spectral_centroid_hz\": {}, \"peak_dbfs\": {}, \"snr_db\": {}, \"fm_slope_hz_per_s\": {}, \"annotation\": \"{}\"}}{}",
            ev.selection_id,
            format_json_f64(ev.begin_time_s),
            format_json_f64(ev.end_time_s),
            format_json_f64(ev.duration_ms),
            format_json_f64(ev.low_freq_hz),
            format_json_f64(ev.high_freq_hz),
            format_json_f64(ev.peak_freq_hz),
            format_json_f64(ev.spectral_centroid_hz),
            format_json_f64(ev.peak_dbfs),
            format_json_f64(ev.snr_db),
            format_json_f64(ev.fm_slope_hz_per_s),
            json_escape(&ev.annotation),
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

/// Writes a serialized JSON summary to `out`, creating parent directories when needed.
pub fn write_json_summary_file(
    out: &std::path::Path,
    json: &str,
    label: &str,
) -> Result<(), String> {
    if let Some(parent) = out.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| {
                format!("Failed creating {label} directory '{}': {e}", parent.display())
            })?;
        }
    }
    std::fs::write(out, json)
        .map_err(|e| format!("Failed writing {label} JSON '{}': {e}", out.display()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crispr_core::{demo_crispr_target_and_offtargets, scan_crispr_candidates};
    use crate::dwc_core::{lint_and_clean_dwc, DwcCleanConfig, DwcDataset};
    use crate::dwc_taxonomy::TaxonBackbone;

    #[test]
    fn batch_summary_json_is_deterministic_and_nan_safe() {
        let a = export_statistical_summary_json(
            "flux",
            "leaf_aci_batch",
            12,
            &[
                ("vcmax", 85.73),
                ("nan_metric", f64::NAN),
                ("inf_metric", f64::INFINITY),
            ],
            &[String::from("line\"1\nline2")],
        );
        let b = export_statistical_summary_json(
            "flux",
            "leaf_aci_batch",
            12,
            &[
                ("vcmax", 85.73),
                ("nan_metric", f64::NAN),
                ("inf_metric", f64::INFINITY),
            ],
            &[String::from("line\"1\nline2")],
        );
        assert_eq!(a, b);
        assert!(a.contains("\"nan_metric\": null"));
        assert!(a.contains("\"inf_metric\": null"));
        assert!(a.contains("\"vcmax\": 85.730000"));
        assert!(a.contains("line\\\"1\\nline2"));
    }

    #[test]
    fn exports_biodiversity_and_crispr_summaries() {
        let bb = TaxonBackbone::default_curated();
        let ds = lint_and_clean_dwc(
            "PNW_Survey",
            DwcDataset::demo_pnw_field_survey_csv(),
            &bb,
            &DwcCleanConfig::default(),
        )
        .expect("demo DwC dataset should lint cleanly");
        let dwc_json = export_biodiversity_summary_json(&ds);
        assert!(dwc_json.contains("\"schema_version\": \"osabt-dwc-summary/v1\""));
        assert!(dwc_json.contains("\"dataset_name\": \"PNW_Survey\""));
        assert!(dwc_json.contains("\"issue_breakdown\":"));

        let (tgt, _) = demo_crispr_target_and_offtargets();
        let (seq, guides) =
            scan_crispr_candidates(&tgt, CrisprNuclease::SpCas9).expect("demo CRISPR scan");
        let crispr_json =
            export_crispr_summary_json("DemoLocus", CrisprNuclease::SpCas9, seq.len(), &guides, 3);
        assert!(crispr_json.contains("\"schema_version\": \"osabt-crispr-summary/v1\""));
        assert!(crispr_json.contains("\"top_guides\": ["));
        assert!(crispr_json.contains("\"candidate_count\":"));
    }

    #[test]
    fn exports_edna_and_popgen_json_summaries_with_cli_temp_files() {
        let edna_out = std::env::temp_dir().join("osabt_edna_cli_test_summary.json");
        let _ = std::fs::remove_file(&edna_out);
        crate::edna_cli::run_edna_cli(crate::edna_cli::EdnaArgs {
            command: Some(crate::edna_cli::EdnaSubcommand::Diversity {
                fastq: None,
                barcodes: None,
                json_out: Some(edna_out.clone()),
            }),
        })
        .expect("edna diversity --json-out should succeed");
        let edna_raw = std::fs::read_to_string(&edna_out).expect("read edna json");
        let _ = std::fs::remove_file(&edna_out);
        assert!(edna_raw.contains("\"schema_version\": \"osabt-edna-diversity/v1\""));
        assert!(edna_raw.contains("\"clean_asv_count\":"));
        assert!(edna_raw.contains("\"samples\": ["));

        let pop_out = std::env::temp_dir().join("osabt_popgen_cli_test_summary.json");
        let _ = std::fs::remove_file(&pop_out);
        crate::popgen_cli::run_popgen_cli(crate::popgen_cli::PopGenArgs {
            command: Some(crate::popgen_cli::PopGenSubcommand::Diversity {
                fasta: None,
                json_out: Some(pop_out.clone()),
            }),
        })
        .expect("popgen diversity --json-out should succeed");
        let pop_raw = std::fs::read_to_string(&pop_out).expect("read popgen json");
        let _ = std::fs::remove_file(&pop_out);
        assert!(pop_raw.contains("\"schema_version\": \"osabt-batch-summary/v1\""));
        assert!(pop_raw.contains("\"nucleotide_diversity_pi\":"));
        assert!(pop_raw.contains("\"tajima_d\":"));
    }

    #[test]
    #[cfg(feature = "cli")]
    fn exports_flux_kinetics_and_survival_cli_json_summaries() {
        let tmp = std::env::temp_dir();

        let aci_out = tmp.join("osabt_flux_aci_test.json");
        let _ = std::fs::remove_file(&aci_out);
        crate::flux_cli::run_flux_cli(crate::flux_cli::FluxArgs {
            command: Some(crate::flux_cli::FluxSubcommand::Aci {
                input: None,
                svg_out: None,
                json_out: Some(aci_out.clone()),
            }),
        })
        .expect("flux aci --json-out should succeed");
        let aci_raw = std::fs::read_to_string(&aci_out).expect("read flux aci json");
        let _ = std::fs::remove_file(&aci_out);
        assert!(aci_raw.contains("\"schema_version\": \"osabt-flux-aci/v1\""));
        assert!(aci_raw.contains("\"vcmax_umol_m2_s\":"));
        assert!(aci_raw.contains("\"limiting_regime_counts\":"));

        let stream_out = tmp.join("osabt_flux_stream_test.json");
        let _ = std::fs::remove_file(&stream_out);
        crate::flux_cli::run_flux_cli(crate::flux_cli::FluxArgs {
            command: Some(crate::flux_cli::FluxSubcommand::Stream {
                input: None,
                svg_out: None,
                json_out: Some(stream_out.clone()),
            }),
        })
        .expect("flux stream --json-out should succeed");
        let stream_raw = std::fs::read_to_string(&stream_out).expect("read flux stream json");
        let _ = std::fs::remove_file(&stream_out);
        assert!(stream_raw.contains("\"tool\": \"flux-stream\""));
        assert!(stream_raw.contains("\"gpp_g_o2_m2_d\":"));
        assert!(stream_raw.contains("\"k600_per_day\":"));

        let inh_out = tmp.join("osabt_kinetics_inhibit_test.json");
        let _ = std::fs::remove_file(&inh_out);
        crate::kinetics_cli::run_kinetics_cli(crate::kinetics_cli::KineticsArgs {
            command: Some(crate::kinetics_cli::KineticsSubcommand::Inhibit {
                input: None,
                svg_out: None,
                json_out: Some(inh_out.clone()),
            }),
        })
        .expect("kinetics inhibit --json-out should succeed");
        let inh_raw = std::fs::read_to_string(&inh_out).expect("read kinetics inhibit json");
        let _ = std::fs::remove_file(&inh_out);
        assert!(inh_raw.contains("\"schema_version\": \"osabt-kinetics-inhibit/v1\""));
        assert!(inh_raw.contains("\"best_ki_nm\":"));
        assert!(inh_raw.contains("\"models\": ["));

        let mor_out = tmp.join("osabt_kinetics_morrison_test.json");
        let _ = std::fs::remove_file(&mor_out);
        crate::kinetics_cli::run_kinetics_cli(crate::kinetics_cli::KineticsArgs {
            command: Some(crate::kinetics_cli::KineticsSubcommand::Morrison {
                input: None,
                fixed_et_nm: None,
                nominal_et_nm: 25.0,
                substrate_um: None,
                km_um: None,
                svg_out: None,
                json_out: Some(mor_out.clone()),
            }),
        })
        .expect("kinetics morrison --json-out should succeed");
        let mor_raw = std::fs::read_to_string(&mor_out).expect("read kinetics morrison json");
        let _ = std::fs::remove_file(&mor_out);
        assert!(mor_raw.contains("\"tool\": \"kinetics-morrison\""));
        assert!(mor_raw.contains("\"active_enzyme_et_nm\":"));

        let km_out = tmp.join("osabt_survival_km_test.json");
        let _ = std::fs::remove_file(&km_out);
        crate::survival_cli::run_survival_cli(crate::survival_cli::SurvivalArgs {
            command: Some(crate::survival_cli::SurvivalSubcommand::Km {
                input: None,
                json_out: Some(km_out.clone()),
            }),
        })
        .expect("survival km --json-out should succeed");
        let km_raw = std::fs::read_to_string(&km_out).expect("read survival km json");
        let _ = std::fs::remove_file(&km_out);
        assert!(km_raw.contains("\"schema_version\": \"osabt-survival-km/v1\""));
        assert!(km_raw.contains("\"strata\": ["));
        assert!(km_raw.contains("\"log_rank\":"));

        let lc_out = tmp.join("osabt_survival_lc50_test.json");
        let _ = std::fs::remove_file(&lc_out);
        crate::survival_cli::run_survival_cli(crate::survival_cli::SurvivalArgs {
            command: Some(crate::survival_cli::SurvivalSubcommand::Lc50 {
                input: None,
                link: crate::survival_cli::LinkArg::Probit,
                svg_out: None,
                json_out: Some(lc_out.clone()),
            }),
        })
        .expect("survival lc50 --json-out should succeed");
        let lc_raw = std::fs::read_to_string(&lc_out).expect("read survival lc50 json");
        let _ = std::fs::remove_file(&lc_out);
        assert!(lc_raw.contains("\"tool\": \"survival-lc50\""));
        assert!(lc_raw.contains("\"lc50\":"));
    }

    #[test]
    #[cfg(feature = "cli")]
    fn exports_epi_and_wildlife_cli_json_summaries() {
        let tmp = std::env::temp_dir();

        let rt_out = tmp.join("osabt_epi_rt_test.json");
        let _ = std::fs::remove_file(&rt_out);
        crate::epi_cli::run_epi_cli(crate::epi_cli::EpiArgs {
            command: Some(crate::epi_cli::EpiSubcommand::Rt {
                input: None,
                si_mean: 4.7,
                si_sd: 2.9,
                window: 7,
                svg_out: None,
                json_out: Some(rt_out.clone()),
            }),
        })
        .expect("epi rt --json-out should succeed");
        let rt_raw = std::fs::read_to_string(&rt_out).expect("read epi rt json");
        let _ = std::fs::remove_file(&rt_out);
        assert!(rt_raw.contains("\"schema_version\": \"osabt-epi-rt/v1\""));
        assert!(rt_raw.contains("\"peak_rt_mean\":"));
        assert!(rt_raw.contains("\"series\": ["));

        let seir_out = tmp.join("osabt_epi_seir_test.json");
        let _ = std::fs::remove_file(&seir_out);
        crate::epi_cli::run_epi_cli(crate::epi_cli::EpiArgs {
            command: Some(crate::epi_cli::EpiSubcommand::Seir {
                pop: 100_000.0,
                r0: 2.8,
                incubation: 3.5,
                infectious: 5.0,
                immune: 0.15,
                days: 160,
                npi_day: Some(35.0),
                npi_reduction: 0.4,
                svg_out: None,
                json_out: Some(seir_out.clone()),
            }),
        })
        .expect("epi seir --json-out should succeed");
        let seir_raw = std::fs::read_to_string(&seir_out).expect("read epi seir json");
        let _ = std::fs::remove_file(&seir_out);
        assert!(seir_raw.contains("\"tool\": \"epi-seir\""));
        assert!(seir_raw.contains("\"herd_immunity_threshold\":"));
        assert!(seir_raw.contains("\"npi_start_day\": 35.000000"));

        let bayes_out = tmp.join("osabt_epi_bayes_test.json");
        let _ = std::fs::remove_file(&bayes_out);
        crate::epi_cli::run_epi_cli(crate::epi_cli::EpiArgs {
            command: Some(crate::epi_cli::EpiSubcommand::Bayes {
                prior: 0.08,
                se: 0.88,
                sp: 0.985,
                negative: false,
                positives: Some(42),
                tested: Some(400),
                json_out: Some(bayes_out.clone()),
            }),
        })
        .expect("epi bayes --json-out should succeed");
        let bayes_raw = std::fs::read_to_string(&bayes_out).expect("read epi bayes json");
        let _ = std::fs::remove_file(&bayes_out);
        assert!(bayes_raw.contains("\"tool\": \"epi-bayes\""));
        assert!(bayes_raw.contains("\"stage_ppv\":"));
        assert!(bayes_raw.contains("\"rg_true_prevalence\":"));

        let power_out = tmp.join("osabt_epi_power_test.json");
        let _ = std::fs::remove_file(&power_out);
        crate::epi_cli::run_epi_cli(crate::epi_cli::EpiArgs {
            command: Some(crate::epi_cli::EpiSubcommand::Power {
                design: String::from("tnd"),
                p0: 0.50,
                effect: 0.60,
                ratio: 2.0,
                alpha: 0.05,
                power: 0.80,
                positivity: Some(0.25),
                svg_out: None,
                json_out: Some(power_out.clone()),
            }),
        })
        .expect("epi power --json-out should succeed");
        let power_raw = std::fs::read_to_string(&power_out).expect("read epi power json");
        let _ = std::fs::remove_file(&power_out);
        assert!(power_raw.contains("\"tool\": \"epi-power\""));
        assert!(power_raw.contains("\"total_fleiss_cc\":"));
        assert!(power_raw.contains("\"total_ari_swabs_needed\":"));

        let occ_out = tmp.join("osabt_wildlife_occ_test.json");
        let _ = std::fs::remove_file(&occ_out);
        crate::wildlife_cli::run_wildlife_cli(crate::wildlife_cli::WildlifeArgs {
            command: Some(crate::wildlife_cli::WildlifeSubcommand::Occupancy {
                input: None,
                svg_out: None,
                json_out: Some(occ_out.clone()),
            }),
        })
        .expect("wildlife occupancy --json-out should succeed");
        let occ_raw = std::fs::read_to_string(&occ_out).expect("read wildlife occ json");
        let _ = std::fs::remove_file(&occ_out);
        assert!(occ_raw.contains("\"schema_version\": \"osabt-wildlife-occupancy/v1\""));
        assert!(occ_raw.contains("\"best_model\":"));
        assert!(occ_raw.contains("\"models\": ["));

        let mr_out = tmp.join("osabt_wildlife_mr_test.json");
        let _ = std::fs::remove_file(&mr_out);
        crate::wildlife_cli::run_wildlife_cli(crate::wildlife_cli::WildlifeArgs {
            command: Some(crate::wildlife_cli::WildlifeSubcommand::Markrecap {
                input: None,
                marked: None,
                captured: None,
                recaptured: None,
                json_out: Some(mr_out.clone()),
            }),
        })
        .expect("wildlife markrecap --json-out should succeed");
        let mr_raw = std::fs::read_to_string(&mr_out).expect("read wildlife mr json");
        let _ = std::fs::remove_file(&mr_out);
        assert!(mr_raw.contains("\"schema_version\": \"osabt-wildlife-markrecap/v1\""));
        assert!(mr_raw.contains("\"closed_capture\": {"));
        assert!(mr_raw.contains("\"cjs_survival\": {"));

        let plan_out = tmp.join("osabt_wildlife_plan_test.json");
        let _ = std::fs::remove_file(&plan_out);
        crate::wildlife_cli::run_wildlife_cli(crate::wildlife_cli::WildlifeArgs {
            command: Some(crate::wildlife_cli::WildlifeSubcommand::Plan {
                psi: 0.55,
                p: 0.40,
                alpha: 0.05,
                target_se: 0.06,
                cost_ratio: 2.0,
                json_out: Some(plan_out.clone()),
            }),
        })
        .expect("wildlife plan --json-out should succeed");
        let plan_raw = std::fs::read_to_string(&plan_out).expect("read wildlife plan json");
        let _ = std::fs::remove_file(&plan_out);
        assert!(plan_raw.contains("\"tool\": \"wildlife-plan\""));
        assert!(plan_raw.contains("\"optimal_k_for_precision\":"));
        assert!(plan_raw.contains("\"required_sites_for_target_se\":"));
    }

    #[cfg(feature = "cli")]
    #[test]
    fn plate_qpcr_and_ecosound_cli_json_out_writes_summaries() {
        let tmp = std::env::temp_dir();

        // 1. plate fit --json-out
        let pf_out = tmp.join("osabt_plate_fit_test.json");
        let _ = std::fs::remove_file(&pf_out);
        crate::plate_cli::run_plate_cli(crate::plate_cli::PlateArgs {
            command: Some(crate::plate_cli::PlateSubcommand::Fit {
                input: None,
                svg_out: None,
                json_out: Some(pf_out.clone()),
            }),
        })
        .expect("plate fit --json-out should succeed");
        let pf_raw = std::fs::read_to_string(&pf_out).expect("read plate fit json");
        let _ = std::fs::remove_file(&pf_out);
        assert!(pf_raw.contains("\"schema_version\": \"osabt-plate-fit/v1\""));
        assert!(pf_raw.contains("\"relative_ec50_nm\":"));

        // 2. plate qc --json-out
        let pq_out = tmp.join("osabt_plate_qc_test.json");
        let _ = std::fs::remove_file(&pq_out);
        crate::plate_cli::run_plate_cli(crate::plate_cli::PlateArgs {
            command: Some(crate::plate_cli::PlateSubcommand::Qc {
                heatmap_svg: None,
                json_out: Some(pq_out.clone()),
            }),
        })
        .expect("plate qc --json-out should succeed");
        let pq_raw = std::fs::read_to_string(&pq_out).expect("read plate qc json");
        let _ = std::fs::remove_file(&pq_out);
        assert!(pq_raw.contains("\"tool\": \"plate-qc\""));
        assert!(pq_raw.contains("\"z_prime_factor\":"));
        assert!(pq_raw.contains("\"ssmd\":"));

        // 3. qpcr quantify --json-out
        let qq_out = tmp.join("osabt_qpcr_quantify_test.json");
        let _ = std::fs::remove_file(&qq_out);
        crate::qpcr_cli::run_qpcr_cli(crate::qpcr_cli::QpcrArgs {
            command: Some(crate::qpcr_cli::QpcrSubcommand::Quantify {
                input: None,
                refs: String::from("ACTB,GAPDH"),
                calibrator: String::from("Control"),
                svg_out: None,
                json_out: Some(qq_out.clone()),
            }),
        })
        .expect("qpcr quantify --json-out should succeed");
        let qq_raw = std::fs::read_to_string(&qq_out).expect("read qpcr quantify json");
        let _ = std::fs::remove_file(&qq_out);
        assert!(qq_raw.contains("\"schema_version\": \"osabt-qpcr-quantify/v1\""));
        assert!(qq_raw.contains("\"fold_change_qbase\":"));

        // 4. qpcr efficiency --json-out
        let qe_out = tmp.join("osabt_qpcr_eff_test.json");
        let _ = std::fs::remove_file(&qe_out);
        crate::qpcr_cli::run_qpcr_cli(crate::qpcr_cli::QpcrArgs {
            command: Some(crate::qpcr_cli::QpcrSubcommand::Efficiency {
                input: None,
                candidates: String::from("ACTB,GAPDH,B2M"),
                json_out: Some(qe_out.clone()),
            }),
        })
        .expect("qpcr efficiency --json-out should succeed");
        let qe_raw = std::fs::read_to_string(&qe_out).expect("read qpcr efficiency json");
        let _ = std::fs::remove_file(&qe_out);
        assert!(qe_raw.contains("\"schema_version\": \"osabt-qpcr-efficiency/v1\""));
        assert!(qe_raw.contains("\"standard_curves\": ["));
        assert!(qe_raw.contains("\"genorm_rankings\": ["));

        // 5. qpcr melt --json-out
        let qm_out = tmp.join("osabt_qpcr_melt_test.json");
        let _ = std::fs::remove_file(&qm_out);
        crate::qpcr_cli::run_qpcr_cli(crate::qpcr_cli::QpcrArgs {
            command: Some(crate::qpcr_cli::QpcrSubcommand::Melt {
                melt: None,
                dimer_cutoff_c: 77.5,
                svg_out: None,
                json_out: Some(qm_out.clone()),
            }),
        })
        .expect("qpcr melt --json-out should succeed");
        let qm_raw = std::fs::read_to_string(&qm_out).expect("read qpcr melt json");
        let _ = std::fs::remove_file(&qm_out);
        assert!(qm_raw.contains("\"schema_version\": \"osabt-qpcr-melt/v1\""));
        assert!(qm_raw.contains("\"primary_tm_c\":"));

        // 6. qpcr miqe --json-out
        let qmiqe_out = tmp.join("osabt_qpcr_miqe_test.json");
        let _ = std::fs::remove_file(&qmiqe_out);
        crate::qpcr_cli::run_qpcr_cli(crate::qpcr_cli::QpcrArgs {
            command: Some(crate::qpcr_cli::QpcrSubcommand::Miqe {
                input: None,
                refs: String::from("ACTB,GAPDH"),
                calibrator: String::from("Control"),
                json_out: Some(qmiqe_out.clone()),
            }),
        })
        .expect("qpcr miqe --json-out should succeed");
        let qmiqe_raw = std::fs::read_to_string(&qmiqe_out).expect("read qpcr miqe json");
        let _ = std::fs::remove_file(&qmiqe_out);
        assert!(qmiqe_raw.contains("\"schema_version\": \"osabt-qpcr-miqe/v1\""));
        assert!(qmiqe_raw.contains("\"pass_count\":"));

        // 7. ecosound indices --json-out
        let ei_out = tmp.join("osabt_ecosound_indices_test.json");
        let _ = std::fs::remove_file(&ei_out);
        crate::ecosound_cli::run_ecosound_cli(crate::ecosound_cli::EcosoundArgs {
            command: Some(crate::ecosound_cli::EcosoundSubcommand::Indices {
                wav: None,
                ultrasonic: false,
                fft_size: 1024,
                anthro_min_hz: 1_000.0,
                anthro_max_hz: 2_000.0,
                bio_min_hz: 2_000.0,
                bio_max_hz: 11_000.0,
                json_out: Some(ei_out.clone()),
            }),
        })
        .expect("ecosound indices --json-out should succeed");
        let ei_raw = std::fs::read_to_string(&ei_out).expect("read ecosound indices json");
        let _ = std::fs::remove_file(&ei_out);
        assert!(ei_raw.contains("\"tool\": \"ecosound-indices\""));
        assert!(ei_raw.contains("\"aci_total\":"));
        assert!(ei_raw.contains("\"ndsi\":"));

        // 8. ecosound slice --json-out
        let es_out = tmp.join("osabt_ecosound_slice_test.json");
        let _ = std::fs::remove_file(&es_out);
        crate::ecosound_cli::run_ecosound_cli(crate::ecosound_cli::EcosoundArgs {
            command: Some(crate::ecosound_cli::EcosoundSubcommand::Slice {
                wav: None,
                ultrasonic: false,
                low_hz: 1_800.0,
                high_hz: 8_000.0,
                snr_db: 12.0,
                min_ms: 100.0,
                merge_gap_ms: 95.0,
                bandpass: false,
                species: String::from("Target Vocalization"),
                clips_dir: None,
                raven_out: None,
                svg_out: None,
                palette: crate::ecosound_cli::CliPalette::Magma,
                json_out: Some(es_out.clone()),
            }),
        })
        .expect("ecosound slice --json-out should succeed");
        let es_raw = std::fs::read_to_string(&es_out).expect("read ecosound slice json");
        let _ = std::fs::remove_file(&es_out);
        assert!(es_raw.contains("\"schema_version\": \"osabt-ecosound-slice/v1\""));
        assert!(es_raw.contains("\"event_count\":"));
    }
}
