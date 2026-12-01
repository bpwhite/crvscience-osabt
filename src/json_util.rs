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
use crate::edna_diversity::CommunityDiversityReport;
use crate::flux_leaf::{FvcbAciFit, FvcbLimitationState, LeafAciPoint};
use crate::flux_stream::{StreamDoPoint, StreamMetabolismReport};
use crate::kinetics_core::{GlobalInhibitionFit, MorrisonTightBindingFit};
use crate::popgen_core::PopGenFastaReport;
use crate::survival_core::{KaplanMeierCurve, LogRankTestResult};
use crate::survival_tox::EcotoxLc50Report;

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
}
