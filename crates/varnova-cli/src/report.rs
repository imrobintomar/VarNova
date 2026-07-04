use std::collections::HashMap;
use std::io::{self, Write};
use std::path::Path;

// ── Per-category stats ────────────────────────────────────────────────────────

#[derive(Default)]
pub struct SnvStats {
    pub total: u64,
    pub func:   HashMap<String, u64>,
    pub exonic: HashMap<String, u64>,
    pub acmg:   HashMap<String, u64>,
    pub af_novel: u64,   // no gnomAD hit
    pub af_rare:  u64,   // < 0.001
    pub af_low:   u64,   // 0.001 – 0.01
    pub af_common: u64,  // > 0.01
    pub clinvar_p_lp: u64,
    pub pp3_evidence: HashMap<String, u64>,  // PP3 criteria hit counters
    pub top_genes: HashMap<String, u64>,
    pub vicc: HashMap<String, u64>,          // somatic mode only
}

#[derive(Default)]
pub struct SvStats {
    pub total: u64,
    pub by_type: HashMap<String, u64>,
    pub clingen_hi_3: u64,
    pub clingen_hi_2: u64,
}

#[derive(Default)]
pub struct MtStats {
    pub total: u64,
    pub hl_class: HashMap<String, u64>,
    pub locus_category: HashMap<String, u64>,
}

// ── Accumulator ──────────────────────────────────────────────────────────────

#[derive(Default)]
pub struct RunStats {
    pub snv: SnvStats,
    pub sv:  SvStats,
    pub mt:  MtStats,
}

impl RunStats {
    /// Parse a SNV TSV line and accumulate statistics.
    /// Assumes fixed columns: 0=Chr 1=Start 2=End 3=Ref 4=Alt 5=Func 6=Gene 7=GeneDetail 8=ExonicFunc 9=AAChange
    /// Then DB cols (variable), then optional ACMG_Classification at second-to-last / last.
    pub fn accumulate_snv(&mut self, line: &str, somatic_mode: bool, gnomad_col: Option<usize>, clinvar_col: Option<usize>) {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 10 {
            return;
        }

        self.snv.total += 1;

        // Functional class (col 5)
        let func = cols[5];
        *self.snv.func.entry(func.to_string()).or_insert(0) += 1;

        // Exonic sub-class (col 8) — only meaningful for exonic variants
        let exonic = cols[8];
        if func == "exonic" || func == "exonic;splicing" {
            *self.snv.exonic.entry(exonic.to_string()).or_insert(0) += 1;
        }

        // Gene (col 6) — count top genes
        let gene = cols[6];
        if gene != "." && !gene.is_empty() {
            for g in gene.split(';') {
                let g = g.trim();
                if !g.is_empty() && g != "." {
                    *self.snv.top_genes.entry(g.to_string()).or_insert(0) += 1;
                }
            }
        }

        // gnomAD AF bucket
        if let Some(af_col) = gnomad_col {
            if let Some(af_str) = cols.get(af_col) {
                match af_str.parse::<f64>().ok() {
                    None => { self.snv.af_novel += 1; }
                    Some(af) if af < 0.001 => { self.snv.af_rare += 1; }
                    Some(af) if af < 0.01  => { self.snv.af_low += 1; }
                    Some(_)                => { self.snv.af_common += 1; }
                }
            } else {
                self.snv.af_novel += 1;
            }
        }

        // ClinVar pathogenic/LP
        if let Some(cv_col) = clinvar_col {
            if let Some(cv_str) = cols.get(cv_col) {
                let sig = cv_str.to_lowercase();
                if sig.contains("pathogenic") && !sig.contains("benign") {
                    self.snv.clinvar_p_lp += 1;
                }
            }
        }

        // ACMG / VICC — last 2 columns in germline, last col (VICC_TIER) in somatic
        if !somatic_mode && cols.len() >= 2 {
            let acmg_class = cols[cols.len() - 2];
            if acmg_class != "." && !acmg_class.is_empty() {
                *self.snv.acmg.entry(acmg_class.to_string()).or_insert(0) += 1;
                // PP3 breakdown from evidence string
                let evidence = cols[cols.len() - 1];
                for crit in evidence.split(',') {
                    let c = crit.trim();
                    if c.starts_with("PP3") || c.starts_with("BP4") {
                        *self.snv.pp3_evidence.entry(c.to_string()).or_insert(0) += 1;
                    }
                }
            }
        } else if somatic_mode && cols.len() >= 1 {
            // VICC_TIER is the last column in somatic mode
            let vicc = cols[cols.len() - 1];
            if vicc.starts_with("TIER_") {
                *self.snv.vicc.entry(vicc.to_string()).or_insert(0) += 1;
            }
        }
    }

    /// Parse an SV TSV line and accumulate statistics.
    /// SV header: Chr Start End Ref Alt SV_Type SV_Len Func Gene ... ClinGen_HI ClinGen_TS
    pub fn accumulate_sv(&mut self, line: &str) {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 6 { return; }
        self.sv.total += 1;
        let sv_type = cols[5];
        *self.sv.by_type.entry(sv_type.to_string()).or_insert(0) += 1;
        // ClinGen HI/TS are the last two columns of sv.tsv
        if cols.len() >= 2 {
            let hi = cols[cols.len() - 2];
            match hi.parse::<i32>().unwrap_or(-1) {
                3 => self.sv.clingen_hi_3 += 1,
                2 => self.sv.clingen_hi_2 += 1,
                _ => {}
            }
        }
    }

    /// Parse an MT TSV line and accumulate statistics.
    /// MT-specific columns are appended after the SNV base — HL_Class and MT_Locus
    /// are at known positions relative to the SNV base length.
    pub fn accumulate_mt(&mut self, line: &str) {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 14 { return; }
        self.mt.total += 1;
        // MT-specific: positions relative to end of SNV base (10+db_cols)
        // HL_Class = first MT col after base header = cols[base_len]
        // But we don't know base_len precisely — use reverse search from end.
        // MT columns (from mt_to_tsv_line): ...snv_base \t HL \t HL_Class \t MT_Locus \t ...
        // They are at fixed positions relative to the END of the line:
        // PON_mtRNA_Pred=-1, PON_mtRNA_Score=-2, MitoTip_Pred=-3, ...
        // HL_Class is 15th from end (approx) — instead, search for known HL_Class values
        for col in &cols {
            match *col {
                "homoplasmic" | "heteroplasmic" | "low-level" => {
                    *self.mt.hl_class.entry(col.to_string()).or_insert(0) += 1;
                }
                c if c.starts_with("MT-") || c == "12S-rRNA" || c == "16S-rRNA"
                     || c == "control-region" || c.starts_with("tRNA-") => {
                    // Locus category
                    let category = if c.starts_with("MT-") {
                        "protein-coding"
                    } else if c.contains("rRNA") {
                        "rRNA"
                    } else if c.starts_with("tRNA-") {
                        "tRNA"
                    } else {
                        "control-region"
                    };
                    *self.mt.locus_category.entry(category.to_string()).or_insert(0) += 1;
                }
                _ => {}
            }
        }
    }

    // ── Output writers ────────────────────────────────────────────────────────

    pub fn write_json(
        &self,
        path: &Path,
        sample: &str,
        assembly: &str,
        elapsed_secs: f64,
        somatic_mode: bool,
    ) -> io::Result<()> {
        let mut f = std::fs::File::create(path)?;
        let snv = &self.snv;
        let total = snv.total + self.sv.total + self.mt.total;

        let date = chrono_date();

        // Build top-genes array (top 20 by count)
        let mut genes: Vec<(&String, &u64)> = snv.top_genes.iter().collect();
        genes.sort_by(|a, b| b.1.cmp(a.1));
        let top_genes_json = genes.iter().take(20)
            .map(|(g, c)| format!(r#"{{"gene":{g:?},"count":{c}}}"#))
            .collect::<Vec<_>>().join(",");

        let func_json       = map_to_json_obj(&snv.func);
        let exonic_json     = map_to_json_obj(&snv.exonic);
        let acmg_json       = map_to_json_obj(&snv.acmg);
        let pp3_json        = map_to_json_obj(&snv.pp3_evidence);
        let vicc_json       = map_to_json_obj(&snv.vicc);
        let sv_type_json    = map_to_json_obj(&self.sv.by_type);
        let hl_json         = map_to_json_obj(&self.mt.hl_class);
        let locus_json      = map_to_json_obj(&self.mt.locus_category);

        write!(f, r#"{{
  "sample": {sample:?},
  "assembly": {assembly:?},
  "run_date": {date:?},
  "runtime_seconds": {elapsed_secs:.1},
  "somatic_mode": {somatic_mode},
  "variant_counts": {{
    "total": {total},
    "snv": {snv_total},
    "sv": {sv_total},
    "mt": {mt_total}
  }},
  "snv": {{
    "func_class": {func_json},
    "exonic_func": {exonic_json},
    "acmg_classification": {acmg_json},
    "pp3_bp4_evidence": {pp3_json},
    "vicc_tier": {vicc_json},
    "clinvar_p_lp": {clinvar_p_lp},
    "af_buckets": {{
      "novel": {af_novel},
      "rare_lt_0_001": {af_rare},
      "low_0_001_to_0_01": {af_low},
      "common_gt_0_01": {af_common}
    }},
    "top_genes": [{top_genes_json}]
  }},
  "sv": {{
    "total": {sv_total},
    "by_type": {sv_type_json},
    "clingen_hi_score3": {clingen3},
    "clingen_hi_score2": {clingen2}
  }},
  "mt": {{
    "total": {mt_total},
    "hl_class": {hl_json},
    "locus_category": {locus_json}
  }}
}}"#,
            sample          = sample,
            assembly        = assembly,
            date            = date,
            elapsed_secs    = elapsed_secs,
            somatic_mode    = somatic_mode,
            total           = total,
            snv_total       = snv.total,
            sv_total        = self.sv.total,
            mt_total        = self.mt.total,
            func_json       = func_json,
            exonic_json     = exonic_json,
            acmg_json       = acmg_json,
            pp3_json        = pp3_json,
            vicc_json       = vicc_json,
            clinvar_p_lp    = snv.clinvar_p_lp,
            af_novel        = snv.af_novel,
            af_rare         = snv.af_rare,
            af_low          = snv.af_low,
            af_common       = snv.af_common,
            sv_type_json    = sv_type_json,
            clingen3        = self.sv.clingen_hi_3,
            clingen2        = self.sv.clingen_hi_2,
            hl_json         = hl_json,
            locus_json      = locus_json,
            top_genes_json  = top_genes_json,
        )?;
        Ok(())
    }

    pub fn write_txt(
        &self,
        path: &Path,
        sample: &str,
        assembly: &str,
        elapsed_secs: f64,
        somatic_mode: bool,
    ) -> io::Result<()> {
        let mut f = std::fs::File::create(path)?;
        let snv = &self.snv;
        let total = snv.total + self.sv.total + self.mt.total;

        writeln!(f, "VarNova Annotation Summary")?;
        writeln!(f, "==========================")?;
        writeln!(f, "Sample:        {sample}")?;
        writeln!(f, "Assembly:      {assembly}")?;
        writeln!(f, "Date:          {}", chrono_date())?;
        writeln!(f, "Mode:          {}", if somatic_mode { "somatic" } else { "germline" })?;
        writeln!(f, "Runtime:       {elapsed_secs:.1}s")?;
        writeln!(f)?;

        writeln!(f, "Variant Counts")?;
        writeln!(f, "--------------")?;
        writeln!(f, "  Total:           {:>12}", fmt_n(total))?;
        writeln!(f, "  SNV / indel:     {:>12}", fmt_n(snv.total))?;
        writeln!(f, "  Structural (SV): {:>12}", fmt_n(self.sv.total))?;
        writeln!(f, "  Mitochondrial:   {:>12}", fmt_n(self.mt.total))?;
        writeln!(f)?;

        if snv.total > 0 {
            writeln!(f, "SNV Functional Class")?;
            writeln!(f, "--------------------")?;
            let mut funcs: Vec<_> = snv.func.iter().collect();
            funcs.sort_by(|a, b| b.1.cmp(a.1));
            for (k, v) in &funcs {
                let pct = **v as f64 / snv.total as f64 * 100.0;
                writeln!(f, "  {:<30} {:>10}  ({:.1}%)", k, fmt_n(**v), pct)?;
            }
            writeln!(f)?;

            if !snv.exonic.is_empty() {
                writeln!(f, "Exonic Sub-class")?;
                writeln!(f, "----------------")?;
                let mut exs: Vec<_> = snv.exonic.iter().collect();
                exs.sort_by(|a, b| b.1.cmp(a.1));
                for (k, v) in &exs {
                    let pct = **v as f64 / snv.total as f64 * 100.0;
                    writeln!(f, "  {:<30} {:>10}  ({:.1}%)", k, fmt_n(**v), pct)?;
                }
                writeln!(f)?;
            }

            if !somatic_mode && !snv.acmg.is_empty() {
                writeln!(f, "ACMG/AMP 2015 Classification")?;
                writeln!(f, "----------------------------")?;
                for label in &["Pathogenic","LikelyPathogenic","VUS","LikelyBenign","Benign"] {
                    let v = snv.acmg.get(*label).copied().unwrap_or(0);
                    let pct = v as f64 / snv.total as f64 * 100.0;
                    writeln!(f, "  {:<20} {:>10}  ({:.2}%)", label, fmt_n(v), pct)?;
                }
                if snv.clinvar_p_lp > 0 {
                    writeln!(f, "\n  ClinVar P/LP variants:    {:>10}", fmt_n(snv.clinvar_p_lp))?;
                }
                if !snv.pp3_evidence.is_empty() {
                    writeln!(f, "\n  PP3/BP4 evidence breakdown:")?;
                    let mut pp3s: Vec<_> = snv.pp3_evidence.iter().collect();
                    pp3s.sort_by(|a, b| b.1.cmp(a.1));
                    for (k, v) in &pp3s {
                        writeln!(f, "    {:<20} {:>10}", k, fmt_n(**v))?;
                    }
                }
                writeln!(f)?;
            }

            if somatic_mode && !snv.vicc.is_empty() {
                writeln!(f, "VICC Somatic Tier")?;
                writeln!(f, "-----------------")?;
                for tier in &["TIER_I","TIER_II","TIER_III","TIER_IV"] {
                    let v = snv.vicc.get(*tier).copied().unwrap_or(0);
                    writeln!(f, "  {:<12} {:>10}", tier, fmt_n(v))?;
                }
                writeln!(f)?;
            }

            if snv.af_novel + snv.af_rare + snv.af_low + snv.af_common > 0 {
                writeln!(f, "Population Frequency (gnomAD)")?;
                writeln!(f, "-----------------------------")?;
                let tot_af = (snv.af_novel + snv.af_rare + snv.af_low + snv.af_common) as f64;
                for (label, v) in [
                    ("Novel (not in gnomAD)", snv.af_novel),
                    ("Rare  (AF < 0.001)",    snv.af_rare),
                    ("Low   (0.001–0.01)",    snv.af_low),
                    ("Common (AF > 0.01)",    snv.af_common),
                ] {
                    let pct = v as f64 / tot_af * 100.0;
                    writeln!(f, "  {:<30} {:>10}  ({:.1}%)", label, fmt_n(v), pct)?;
                }
                writeln!(f)?;
            }

            // Top 10 genes
            if !snv.top_genes.is_empty() {
                writeln!(f, "Top 10 Genes by Variant Count")?;
                writeln!(f, "-----------------------------")?;
                let mut genes: Vec<_> = snv.top_genes.iter().collect();
                genes.sort_by(|a, b| b.1.cmp(a.1));
                for (g, v) in genes.iter().take(10) {
                    writeln!(f, "  {:<20} {:>8}", g, fmt_n(**v))?;
                }
                writeln!(f)?;
            }
        }

        if self.sv.total > 0 {
            writeln!(f, "Structural Variants")?;
            writeln!(f, "-------------------")?;
            let mut svs: Vec<_> = self.sv.by_type.iter().collect();
            svs.sort_by(|a, b| b.1.cmp(a.1));
            for (k, v) in &svs {
                let pct = **v as f64 / self.sv.total as f64 * 100.0;
                writeln!(f, "  {:<10} {:>10}  ({:.1}%)", k, fmt_n(**v), pct)?;
            }
            if self.sv.clingen_hi_3 + self.sv.clingen_hi_2 > 0 {
                writeln!(f, "  ClinGen HI score 3: {:>8}", fmt_n(self.sv.clingen_hi_3))?;
                writeln!(f, "  ClinGen HI score 2: {:>8}", fmt_n(self.sv.clingen_hi_2))?;
            }
            writeln!(f)?;
        }

        if self.mt.total > 0 {
            writeln!(f, "Mitochondrial Variants")?;
            writeln!(f, "----------------------")?;
            for (k, v) in sorted_map(&self.mt.hl_class) {
                writeln!(f, "  {:<20} {:>10}", k, fmt_n(v))?;
            }
            for (k, v) in sorted_map(&self.mt.locus_category) {
                writeln!(f, "  {:<20} {:>10}", k, fmt_n(v))?;
            }
        }

        Ok(())
    }

    pub fn write_html(
        &self,
        path: &Path,
        sample: &str,
        assembly: &str,
        elapsed_secs: f64,
        somatic_mode: bool,
    ) -> io::Result<()> {
        let snv = &self.snv;
        let total = snv.total + self.sv.total + self.mt.total;
        let date = chrono_date();

        let acmg_chart = if !somatic_mode && !snv.acmg.is_empty() {
            let order = ["Pathogenic","LikelyPathogenic","VUS","LikelyBenign","Benign"];
            let colors = ["#d62728","#ff7f0e","#9467bd","#2ca02c","#1f77b4"];
            svg_donut(&order, &colors, &snv.acmg, snv.total)
        } else if somatic_mode && !snv.vicc.is_empty() {
            let order = ["TIER_I","TIER_II","TIER_III","TIER_IV"];
            let colors = ["#d62728","#ff7f0e","#1f77b4","#7f7f7f"];
            svg_donut(&order, &colors, &snv.vicc, snv.total)
        } else {
            String::new()
        };

        let func_chart = if !snv.func.is_empty() {
            svg_hbar(&snv.func, snv.total, 380)
        } else {
            String::new()
        };

        let sv_chart = if self.sv.total > 0 {
            svg_hbar(&self.sv.by_type, self.sv.total, 240)
        } else {
            String::new()
        };

        let acmg_table = if !somatic_mode && !snv.acmg.is_empty() {
            let order = ["Pathogenic","LikelyPathogenic","VUS","LikelyBenign","Benign"];
            let mut rows = String::new();
            for label in &order {
                let v = snv.acmg.get(*label).copied().unwrap_or(0);
                let pct = v as f64 / snv.total as f64 * 100.0;
                let cls = match *label {
                    "Pathogenic"       => "acmg-p",
                    "LikelyPathogenic" => "acmg-lp",
                    "VUS"              => "acmg-vus",
                    "LikelyBenign"     => "acmg-lb",
                    _                  => "acmg-b",
                };
                rows.push_str(&format!(
                    "<tr><td class=\"{cls}\">{label}</td><td class=\"num\">{}</td><td class=\"num\">{:.2}%</td></tr>",
                    fmt_n(v), pct
                ));
            }
            format!(r#"<table class="stat-table">
              <thead><tr><th>ACMG Class</th><th>Count</th><th>%</th></tr></thead>
              <tbody>{rows}</tbody></table>"#)
        } else { String::new() };

        let top_genes_html = {
            let mut genes: Vec<_> = snv.top_genes.iter().collect();
            genes.sort_by(|a, b| b.1.cmp(a.1));
            let mut rows = String::new();
            for (g, v) in genes.iter().take(15) {
                rows.push_str(&format!(
                    "<tr><td>{g}</td><td class=\"num\">{}</td></tr>", fmt_n(**v)
                ));
            }
            if rows.is_empty() { String::new() } else {
                format!(r#"<table class="stat-table">
                  <thead><tr><th>Gene</th><th>Variants</th></tr></thead>
                  <tbody>{rows}</tbody></table>"#)
            }
        };

        let af_html = if snv.af_novel + snv.af_rare + snv.af_low + snv.af_common > 0 {
            let tot = (snv.af_novel + snv.af_rare + snv.af_low + snv.af_common) as f64;
            let mut rows = String::new();
            for (label, v) in [
                ("Novel", snv.af_novel), ("Rare &lt;0.1%", snv.af_rare),
                ("Low 0.1–1%", snv.af_low), ("Common &gt;1%", snv.af_common),
            ] {
                let pct = v as f64 / tot * 100.0;
                rows.push_str(&format!(
                    "<tr><td>{label}</td><td class=\"num\">{}</td><td class=\"num\">{:.1}%</td></tr>",
                    fmt_n(v), pct
                ));
            }
            format!(r#"<table class="stat-table">
              <thead><tr><th>AF Bucket</th><th>Count</th><th>%</th></tr></thead>
              <tbody>{rows}</tbody></table>"#)
        } else { String::new() };

        let html = format!(r#"<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>VarNova Report — {sample}</title>
<style>
:root {{
  --bg: #f8f9fa; --surface: #fff; --border: #dee2e6;
  --text: #212529; --muted: #6c757d;
  --p:  #d62728; --lp: #ff7f0e; --vus: #9467bd; --lb: #2ca02c; --b: #1f77b4;
  --accent: #2563eb;
}}
@media (prefers-color-scheme: dark) {{
  :root {{ --bg: #1a1a2e; --surface: #16213e; --border: #2d3561;
           --text: #e0e0e0; --muted: #9a9ab0; }}
}}
:root[data-theme="light"] {{ --bg:#f8f9fa;--surface:#fff;--border:#dee2e6;--text:#212529;--muted:#6c757d; }}
:root[data-theme="dark"]  {{ --bg:#1a1a2e;--surface:#16213e;--border:#2d3561;--text:#e0e0e0;--muted:#9a9ab0; }}
*,*::before,*::after {{ box-sizing: border-box; margin: 0; padding: 0; }}
body {{ font-family: ui-monospace,SFMono-Regular,Menlo,monospace;
        font-size:13px; background:var(--bg); color:var(--text); padding:24px; }}
h1 {{ font-size:20px; margin-bottom:4px; color:var(--text); }}
.meta {{ color:var(--muted); font-size:11px; margin-bottom:24px; }}
.grid {{ display:grid; grid-template-columns:repeat(auto-fill,minmax(340px,1fr)); gap:16px; }}
.card {{ background:var(--surface); border:1px solid var(--border);
         border-radius:6px; padding:16px; }}
.card h2 {{ font-size:13px; font-weight:700; text-transform:uppercase;
             letter-spacing:.06em; color:var(--muted); margin-bottom:12px; }}
.stat-row {{ display:flex; justify-content:space-between; padding:3px 0;
              border-bottom:1px solid var(--border); }}
.stat-row:last-child {{ border-bottom:none; }}
.num {{ text-align:right; font-variant-numeric:tabular-nums; }}
.big {{ font-size:28px; font-weight:700; color:var(--accent); }}
.stat-table {{ width:100%; border-collapse:collapse; }}
.stat-table th {{ text-align:left; padding:3px 6px; border-bottom:2px solid var(--border);
                   color:var(--muted); font-size:11px; }}
.stat-table td {{ padding:3px 6px; border-bottom:1px solid var(--border); }}
.stat-table .num {{ text-align:right; }}
.acmg-p  {{ color:var(--p);  font-weight:700; }}
.acmg-lp {{ color:var(--lp); font-weight:700; }}
.acmg-vus{{ color:var(--vus);}}
.acmg-lb {{ color:var(--lb); }}
.acmg-b  {{ color:var(--b);  }}
svg text {{ font-family:ui-monospace,SFMono-Regular,Menlo,monospace; fill:var(--text); }}
</style>
</head>
<body>
<h1>VarNova Annotation Report</h1>
<p class="meta">Sample: <strong>{sample}</strong> &nbsp;|&nbsp;
   Assembly: <strong>{assembly}</strong> &nbsp;|&nbsp;
   Date: {date} &nbsp;|&nbsp;
   Runtime: {elapsed_secs:.1}s &nbsp;|&nbsp;
   Mode: {mode}</p>

<div class="grid">

<div class="card">
  <h2>Variant Counts</h2>
  <div class="stat-row"><span>Total variants</span><span class="big">{total_fmt}</span></div>
  <div class="stat-row"><span>SNV / indel</span><span class="num">{snv_fmt}</span></div>
  <div class="stat-row"><span>Structural (SV)</span><span class="num">{sv_fmt}</span></div>
  <div class="stat-row"><span>Mitochondrial</span><span class="num">{mt_fmt}</span></div>
  {clinvar_row}
</div>

{acmg_card}

<div class="card">
  <h2>Functional Class</h2>
  {func_chart}
</div>

{af_card}

{top_genes_card}

{sv_card}

{mt_card}

</div>
</body>
</html>"#,
            sample        = sample,
            assembly      = assembly,
            date          = date,
            elapsed_secs  = elapsed_secs,
            mode          = if somatic_mode { "somatic" } else { "germline" },
            total_fmt     = fmt_n(total),
            snv_fmt       = fmt_n(snv.total),
            sv_fmt        = fmt_n(self.sv.total),
            mt_fmt        = fmt_n(self.mt.total),
            clinvar_row   = if snv.clinvar_p_lp > 0 {
                format!(r#"<div class="stat-row"><span>ClinVar P/LP</span><span class="num acmg-p">{}</span></div>"#,
                    fmt_n(snv.clinvar_p_lp))
            } else { String::new() },
            acmg_card     = if !acmg_chart.is_empty() || !acmg_table.is_empty() {
                let title = if somatic_mode { "VICC Somatic Tier" } else { "ACMG Classification" };
                format!(r#"<div class="card"><h2>{title}</h2>{acmg_chart}{acmg_table}</div>"#,
                    title=title, acmg_chart=acmg_chart, acmg_table=acmg_table)
            } else { String::new() },
            func_chart    = func_chart,
            af_card       = if !af_html.is_empty() {
                format!(r#"<div class="card"><h2>Population Frequency (gnomAD)</h2>{af_html}</div>"#)
            } else { String::new() },
            top_genes_card = if !top_genes_html.is_empty() {
                format!(r#"<div class="card"><h2>Top Genes by Variant Count</h2>{top_genes_html}</div>"#)
            } else { String::new() },
            sv_card       = if self.sv.total > 0 {
                format!(r#"<div class="card"><h2>SV Type Distribution</h2>{sv_chart}</div>"#,
                    sv_chart=sv_chart)
            } else { String::new() },
            mt_card       = if self.mt.total > 0 {
                let mut rows = String::new();
                for (k, v) in sorted_map(&self.mt.hl_class) {
                    rows.push_str(&format!(
                        r#"<div class="stat-row"><span>{k}</span><span class="num">{}</span></div>"#,
                        fmt_n(v)));
                }
                for (k, v) in sorted_map(&self.mt.locus_category) {
                    rows.push_str(&format!(
                        r#"<div class="stat-row"><span>{k}</span><span class="num">{}</span></div>"#,
                        fmt_n(v)));
                }
                format!(r#"<div class="card"><h2>Mitochondrial Variants</h2>{rows}</div>"#)
            } else { String::new() },
        );

        std::fs::write(path, html)?;
        Ok(())
    }
}

// ── SVG chart helpers ─────────────────────────────────────────────────────────

fn svg_donut(order: &[&str], colors: &[&str], map: &HashMap<String, u64>, total: u64) -> String {
    if total == 0 { return String::new(); }
    let r = 60.0f64;
    let cx = 80.0f64;
    let cy = 70.0f64;
    let mut paths = String::new();
    let mut legend = String::new();
    let mut angle = -90.0f64; // start at 12 o'clock

    for (i, &label) in order.iter().enumerate() {
        let v = map.get(label).copied().unwrap_or(0);
        if v == 0 { continue; }
        let color = colors[i % colors.len()];
        let frac = v as f64 / total as f64;
        let sweep = frac * 360.0;
        let start_rad = angle.to_radians();
        let end_rad   = (angle + sweep).to_radians();
        let x1 = cx + r * start_rad.cos();
        let y1 = cy + r * start_rad.sin();
        let x2 = cx + r * end_rad.cos();
        let y2 = cy + r * end_rad.sin();
        let large = if sweep > 180.0 { 1 } else { 0 };
        paths.push_str(&format!(
            r#"<path d="M{cx},{cy} L{x1:.2},{y1:.2} A{r},{r} 0 {large},1 {x2:.2},{y2:.2} Z" fill="{color}" opacity="0.9"/>"#
        ));
        // Legend entry
        let ly = 10.0 + i as f64 * 16.0;
        legend.push_str(&format!(
            r#"<rect x="165" y="{ly:.0}" width="10" height="10" fill="{color}"/>
               <text x="179" y="{}" font-size="10">{label} ({:.1}%)</text>"#,
            ly + 9.0, frac * 100.0
        ));
        angle += sweep;
    }
    // Donut hole
    paths.push_str(&format!(
        r#"<circle cx="{cx}" cy="{cy}" r="{}" fill="var(--surface)"/>"#,
        r * 0.5
    ));

    format!(r#"<svg viewBox="0 0 360 145" style="width:100%;max-width:360px">{paths}{legend}</svg>"#)
}

fn svg_hbar(map: &HashMap<String, u64>, total: u64, height: u32) -> String {
    if total == 0 || map.is_empty() { return String::new(); }
    let mut items: Vec<_> = map.iter().collect();
    items.sort_by(|a, b| b.1.cmp(a.1));
    let items: Vec<_> = items.iter().take(10).collect();
    let row_h = height as f64 / items.len().max(1) as f64;
    let bar_h = (row_h * 0.6).max(8.0).min(22.0);
    let label_w = 140.0f64;
    let bar_max  = 160.0f64;
    let svg_h = row_h * items.len() as f64 + 4.0;

    let mut bars = String::new();
    for (i, (label, &v)) in items.iter().enumerate() {
        let y = i as f64 * row_h + (row_h - bar_h) / 2.0;
        let w = (v as f64 / total as f64 * bar_max).max(1.0);
        let pct = v as f64 / total as f64 * 100.0;
        let short = if label.len() > 20 { &label[..20] } else { label.as_str() };
        bars.push_str(&format!(
            r#"<text x="{lx:.0}" y="{ty:.0}" font-size="10" text-anchor="end">{short}</text>
               <rect x="{bx:.0}" y="{y:.0}" width="{w:.1}" height="{bar_h:.0}" fill="var(--accent)" opacity="0.75" rx="2"/>
               <text x="{tx:.0}" y="{ty:.0}" font-size="10">{pct:.1}%</text>"#,
            lx  = label_w - 4.0,
            bx  = label_w,
            ty  = y + bar_h * 0.75,
            tx  = label_w + w + 4.0,
            y   = y,
            w   = w,
            bar_h = bar_h,
            short = short,
            pct   = pct,
        ));
    }

    format!(r#"<svg viewBox="0 0 320 {svg_h:.0}" style="width:100%">{bars}</svg>"#)
}

// ── Helpers ───────────────────────────────────────────────────────────────────

fn map_to_json_obj(map: &HashMap<String, u64>) -> String {
    if map.is_empty() { return "{}".to_string(); }
    let entries: Vec<String> = map.iter()
        .map(|(k, v)| format!("    {k:?}: {v}"))
        .collect();
    format!("{{\n{}\n  }}", entries.join(",\n"))
}

fn sorted_map(map: &HashMap<String, u64>) -> Vec<(String, u64)> {
    let mut v: Vec<_> = map.iter().map(|(k, &v)| (k.clone(), v)).collect();
    v.sort_by(|a, b| b.1.cmp(&a.1));
    v
}

fn fmt_n(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 { out.push(','); }
        out.push(c);
    }
    out.chars().rev().collect()
}

fn chrono_date() -> String {
    // Use file-system mtime of /proc/self — a portable "now" without chrono
    if let Ok(meta) = std::fs::metadata("/proc/self") {
        if let Ok(t) = meta.modified() {
            let secs = t.duration_since(std::time::UNIX_EPOCH)
                .unwrap_or_default().as_secs();
            let days = secs / 86400;
            let y = 1970 + days / 365;
            let d = days % 365;
            let m = d / 30 + 1;
            let dd = d % 30 + 1;
            return format!("{y}-{m:02}-{dd:02}");
        }
    }
    "unknown".to_string()
}
