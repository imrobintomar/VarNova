"use client";

import { useState, useEffect, useRef } from "react";
import Link from "next/link";

/* ── Sidebar nav ─────────────────────────────────────────────────── */
const NAV = [
  {
    group: "Getting Started",
    items: [
      { id: "installation",  label: "Installation" },
      { id: "quickstart",    label: "Quick Start" },
      { id: "databases",     label: "Database Setup" },
    ],
  },
  {
    group: "Commands",
    items: [
      { id: "cmd-gene",      label: "varnova gene" },
      { id: "cmd-table",     label: "varnova table" },
      { id: "cmd-filter",    label: "varnova filter" },
      { id: "cmd-download",  label: "varnova download" },
    ],
  },
  {
    group: "Real-World Examples",
    items: [
      { id: "ex-exome",      label: "Clinical Exome" },
      { id: "ex-rare",       label: "Rare Disease Cohort" },
      { id: "ex-somatic",    label: "Somatic Tumor" },
      { id: "ex-mt",         label: "Mitochondrial Disease" },
    ],
  },
  {
    group: "Reference",
    items: [
      { id: "output-format", label: "Output Columns" },
      { id: "func-classes",  label: "Functional Classes" },
      { id: "acmg",          label: "ACMG Classification" },
    ],
  },
];

/* ── Primitives ──────────────────────────────────────────────────── */
function Code({ children }: { children: string }) {
  return (
    <code className="font-mono text-[0.82em] bg-[#0f1117] text-[#7dd3fc] px-1.5 py-0.5 rounded">
      {children}
    </code>
  );
}

function Note({ children }: { children: React.ReactNode }) {
  return (
    <div className="flex gap-3 border border-teal/25 bg-teal/[0.04] rounded-xl px-4 py-3 my-5 text-sm text-ink/75 leading-relaxed">
      <span className="text-teal mt-0.5 flex-shrink-0">
        <svg width="16" height="16" viewBox="0 0 16 16" fill="none">
          <circle cx="8" cy="8" r="7" stroke="#020229" strokeWidth="1.5"/>
          <path d="M8 5v1M8 8v4" stroke="#020229" strokeWidth="1.5" strokeLinecap="round"/>
        </svg>
      </span>
      <span>{children}</span>
    </div>
  );
}

function Warn({ children }: { children: React.ReactNode }) {
  return (
    <div className="flex gap-3 border border-amber-300/40 bg-amber-50 rounded-xl px-4 py-3 my-5 text-sm text-ink/75 leading-relaxed">
      <span className="text-amber-500 mt-0.5 flex-shrink-0">
        <svg width="16" height="16" viewBox="0 0 16 16" fill="none">
          <path d="M8 2L1.5 14h13L8 2z" stroke="#f59e0b" strokeWidth="1.5" strokeLinejoin="round"/>
          <path d="M8 7v3" stroke="#f59e0b" strokeWidth="1.5" strokeLinecap="round"/>
          <circle cx="8" cy="12" r="0.5" fill="#f59e0b" stroke="#f59e0b"/>
        </svg>
      </span>
      <span>{children}</span>
    </div>
  );
}

function Shell({ children, title }: { children: string; title?: string }) {
  const [copied, setCopied] = useState(false);
  const copy = () => {
    navigator.clipboard.writeText(children.trim());
    setCopied(true);
    setTimeout(() => setCopied(false), 1800);
  };
  return (
    <div className="my-5 rounded-xl overflow-hidden border border-white/5 shadow-sm">
      {title && (
        <div className="bg-[#1a1d27] px-4 py-2 flex items-center justify-between border-b border-white/6">
          <span className="text-[11px] font-semibold text-slate-400 font-mono tracking-wide">{title}</span>
          <button
            onClick={copy}
            className="text-[10px] font-medium text-slate-500 hover:text-slate-300 transition-colors flex items-center gap-1.5"
          >
            {copied ? (
              <>
                <svg width="11" height="11" viewBox="0 0 12 12" fill="none">
                  <path d="M2 6l3 3 5-5" stroke="#10b981" strokeWidth="1.5" strokeLinecap="round" strokeLinejoin="round"/>
                </svg>
                Copied
              </>
            ) : (
              <>
                <svg width="11" height="11" viewBox="0 0 12 12" fill="none">
                  <rect x="4" y="4" width="7" height="7" rx="1" stroke="currentColor" strokeWidth="1.2"/>
                  <path d="M8 4V2a1 1 0 0 0-1-1H2a1 1 0 0 0-1 1v5a1 1 0 0 0 1 1h2" stroke="currentColor" strokeWidth="1.2"/>
                </svg>
                Copy
              </>
            )}
          </button>
        </div>
      )}
      <div className="bg-[#0f1117] px-5 py-4 overflow-x-auto">
        <pre className="text-sm font-mono text-[#e2e8f0] leading-relaxed whitespace-pre">{children.trim()}</pre>
      </div>
    </div>
  );
}

function Table({ headers, rows }: { headers: string[]; rows: string[][] }) {
  return (
    <div className="my-5 overflow-x-auto rounded-xl border border-ink/8">
      <table className="w-full text-sm border-collapse">
        <thead>
          <tr className="bg-[#F5F3EE] border-b border-ink/8">
            {headers.map((h, i) => (
              <th key={i} className="px-4 py-2.5 text-left text-xs font-bold tracking-widest uppercase text-ink/50">
                {h}
              </th>
            ))}
          </tr>
        </thead>
        <tbody>
          {rows.map((row, i) => (
            <tr key={i} className="border-b border-ink/5 last:border-0 hover:bg-ink/2 transition-colors">
              {row.map((cell, j) => (
                <td key={j} className="px-4 py-2.5 font-mono text-xs text-ink/70 align-top whitespace-nowrap">
                  {cell}
                </td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function H2({ id, children }: { id: string; children: React.ReactNode }) {
  return (
    <h2 id={id} className="text-2xl font-black text-ink tracking-tight mt-14 mb-4 scroll-mt-24 flex items-center gap-3">
      <a href={`#${id}`} className="text-ink/15 hover:text-teal transition-colors text-base">#</a>
      {children}
    </h2>
  );
}

function H3({ id, children }: { id?: string; children: React.ReactNode }) {
  return (
    <h3 id={id} className="text-base font-bold text-ink mt-8 mb-3 scroll-mt-24">
      {children}
    </h3>
  );
}

function P({ children }: { children: React.ReactNode }) {
  return <p className="text-sm text-ink/65 leading-[1.8] my-3">{children}</p>;
}

/* ────────────────────────────────────────────────────────────────── */
export default function DocsPage() {
  const [active, setActive] = useState("installation");
  const contentRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    const allIds = NAV.flatMap((g) => g.items.map((i) => i.id));
    const observer = new IntersectionObserver(
      (entries) => {
        for (const entry of entries) {
          if (entry.isIntersecting) setActive(entry.target.id);
        }
      },
      { rootMargin: "-20% 0px -70% 0px" }
    );
    allIds.forEach((id) => {
      const el = document.getElementById(id);
      if (el) observer.observe(el);
    });
    return () => observer.disconnect();
  }, []);

  return (
    <div className="min-h-screen bg-white">
      {/* Top bar */}
      <header className="sticky top-0 z-50 bg-white/90 backdrop-blur border-b border-ink/6 px-6 h-14 flex items-center justify-between">
        <div className="flex items-center gap-6">
          <Link href="/" className="flex items-center gap-2">
            <span className="text-base font-black text-ink tracking-tight">VarNova</span>
            <span className="text-xs text-ink/30 font-medium">/ docs</span>
          </Link>
          <span className="hidden md:block text-xs font-semibold text-teal bg-teal/8 border border-teal/20 px-2.5 py-0.5 rounded-full">
            v0.1
          </span>
        </div>
        <div className="flex items-center gap-4">
          <Link href="/" className="text-xs font-medium text-ink/50 hover:text-ink transition-colors">
            Back to site
          </Link>
          <a
            href="https://github.com/imrobintomar/VarNova_Private"
            className="text-xs font-bold text-white bg-ink px-3.5 py-1.5 rounded-full hover:bg-ink/80 transition-colors"
          >
            GitHub
          </a>
        </div>
      </header>

      <div className="flex max-w-7xl mx-auto">
        {/* Sidebar */}
        <aside className="hidden lg:block w-56 xl:w-64 flex-shrink-0 sticky top-14 h-[calc(100vh-3.5rem)] overflow-y-auto border-r border-ink/6 py-8 px-4">
          {NAV.map((group) => (
            <div key={group.group} className="mb-7">
              <p className="text-[10px] font-bold tracking-[0.18em] uppercase text-ink/35 px-3 mb-2">
                {group.group}
              </p>
              <ul className="space-y-0.5">
                {group.items.map((item) => (
                  <li key={item.id}>
                    <a
                      href={`#${item.id}`}
                      className={`block px-3 py-1.5 rounded-lg text-xs font-medium transition-colors ${
                        active === item.id
                          ? "bg-teal/8 text-teal"
                          : "text-ink/50 hover:text-ink hover:bg-ink/4"
                      }`}
                      onClick={() => setActive(item.id)}
                    >
                      {item.label}
                    </a>
                  </li>
                ))}
              </ul>
            </div>
          ))}
        </aside>

        {/* Main content */}
        <main ref={contentRef} className="flex-1 min-w-0 px-6 md:px-12 py-12 max-w-3xl">

          {/* Page title */}
          <div className="mb-12 pb-8 border-b border-ink/6">
            <p className="text-xs font-bold tracking-[0.2em] uppercase text-teal mb-3">Documentation</p>
            <h1 className="text-4xl font-black text-ink tracking-tight leading-none mb-3">
              VarNova User Guide
            </h1>
            <p className="text-sm text-ink/55 leading-relaxed max-w-xl">
              VarNova is a high-performance genomic variant annotator written in Rust.
              It annotates SNVs, indels, structural variants, and mitochondrial variants
              against gene databases and clinical databases in a single pass.
            </p>
          </div>

          {/* ── INSTALLATION ─────────────────────────────────────── */}
          <H2 id="installation">Installation</H2>

          <P>
            Download the pre-built binary for your platform from the GitHub Releases page.
            VarNova ships as a single static binary with no Perl, Python, or Java runtime dependency.
          </P>

          <H3 id="install-linux">Linux (x86_64)</H3>
          <Shell title="terminal">
{`# Download the latest release
curl -LO https://github.com/imrobintomar/VarNova_Private/releases/latest/download/varnova-linux-x86_64.tar.gz

# Extract
tar -xzf varnova-linux-x86_64.tar.gz

# Move to PATH
sudo mv varnova /usr/local/bin/

# Verify
varnova --version`}
          </Shell>

          <H3 id="install-macos">macOS</H3>
          <Shell title="terminal">
{`# Apple Silicon (M1 / M2 / M3)
curl -LO https://github.com/imrobintomar/VarNova_Private/releases/latest/download/varnova-macos-arm64.tar.gz

# Intel
curl -LO https://github.com/imrobintomar/VarNova_Private/releases/latest/download/varnova-macos-x86_64.tar.gz

tar -xzf varnova-macos-*.tar.gz
sudo mv varnova /usr/local/bin/`}
          </Shell>

          <Note>
            On macOS, allow the binary under <strong>System Settings - Privacy and Security</strong> the
            first time you run it.
          </Note>

          <H3 id="verify">Verify</H3>
          <Shell title="terminal">
{`varnova --version
# VarNova 0.1.0

varnova --help`}
          </Shell>

          {/* ── QUICK START ──────────────────────────────────────── */}
          <H2 id="quickstart">Quick Start</H2>

          <P>
            This section shows you how to annotate a VCF file in under five minutes.
            A gene database file is required. See{" "}
            <a href="#databases" className="text-teal underline underline-offset-2">Database Setup</a>{" "}
            below to download one.
          </P>

          <H3>Step 1 - Gene annotation</H3>
          <P>
            The simplest invocation. Each variant gets a functional consequence
            (<Code>FUNC</Code>), a gene symbol, and a transcript-level HGVS detail.
          </P>
          <Shell title="terminal">
{`varnova gene \\
  -i patient.vcf \\
  -d humandb/hg38_refGene.txt \\
  -o annotated.tsv`}
          </Shell>

          <H3>Step 2 - Full clinical pipeline</H3>
          <P>
            The <Code>table</Code> command runs gene annotation plus all filter database
            lookups in one pass. This is the command used for clinical workflows.
          </P>
          <Shell title="terminal">
{`varnova table \\
  -i patient.vcf \\
  --gene-db   humandb/hg38_refGene.txt \\
  --filter-db humandb/hg38_gnomad41_exome.txt \\
  --filter-db humandb/hg38_clinvar_20260606.txt \\
  --filter-db humandb/hg38_avsnp151.txt \\
  --filter-db humandb/hg38_dbnsfp47a.txt \\
  --label gnomAD_AF \\
  --label ClinVar \\
  --label rsID \\
  --label dbNSFP \\
  -o annotated.tsv -v`}
          </Shell>

          <P>
            The <Code>-v</Code> flag prints loading progress and a per-100k variant
            throughput counter. Use <Code>-vv</Code> for full debug output.
          </P>

          {/* ── DATABASES ────────────────────────────────────────── */}
          <H2 id="databases">Database Setup</H2>

          <P>
            VarNova reads annotation databases from a local directory. The built-in{" "}
            <Code>varnova download</Code> command fetches all databases directly from their
            primary sources: UCSC, NCBI, gnomAD, ClinVar, MITOMAP, and COSMIC.
          </P>

          <Shell title="terminal">
{`# Create your database directory
mkdir -p ~/humandb

# Download gene and core filter databases (hg38)
varnova download \\
  --build hg38 \\
  --db refGene \\
  --db ensGene \\
  --db gnomad41_exome \\
  --db gnomad41_genome \\
  --db clinvar_20260606 \\
  --db avsnp151 \\
  --db dbnsfp47a \\
  --db cosmic_v100 \\
  --db gnomad_sv \\
  --db dgv \\
  --db mitomap_disease \\
  --db mitomap_freq \\
  --db hmtdb \\
  --db mitotip \\
  --db pon_mtrna \\
  --db gnomad_constraint \\
  --outdir ~/humandb`}
          </Shell>

          <H3 id="db-types">Available databases</H3>

          <Table
            headers={["File", "Category", "Description"]}
            rows={[
              ["hg38_refGene.txt",                      "Gene model",    "RefSeq gene definitions (UCSC)"],
              ["hg38_ensGene.txt",                      "Gene model",    "Ensembl gene definitions"],
              ["hg38_knownGene.txt",                    "Gene model",    "UCSC KnownGene definitions"],
              ["hg38_gnomad41_exome.txt",               "Population",    "gnomAD v4.1.1 exome allele frequencies"],
              ["hg38_gnomad41_genome.txt",              "Population",    "gnomAD v4.1.1 genome allele frequencies"],
              ["hg38_avsnp151.txt",                     "Population",    "dbSNP 151 rsID lookup"],
              ["hg38_clinvar_20260606.txt",             "Clinical",      "ClinVar clinical significance and disease name"],
              ["hg38_dbnsfp47a.txt",                    "Clinical",      "dbNSFP 4.7a - 30+ in silico pathogenicity scores"],
              ["hg38_Cosmic_GenomeScreensMutant_v100.txt","Somatic",     "COSMIC v100 somatic mutations"],
              ["hg38_gnomad_sv.txt",                    "Structural",    "gnomAD structural variant frequencies"],
              ["hg38_dgv.txt",                          "Structural",    "DGV - Database of Genomic Variants"],
              ["hg38_mitomap_disease.txt",              "Mitochondrial", "MITOMAP disease-associated mtDNA variants"],
              ["hg38_mitomap_freq.txt",                 "Mitochondrial", "MITOMAP population frequency table"],
              ["hg38_hmtdb.txt",                        "Mitochondrial", "HmtDB - human mitochondrial database"],
              ["hg38_mitotip.txt",                      "Mitochondrial", "MitoTIP tRNA pathogenicity scores"],
              ["hg38_pon_mtrna.txt",                    "Mitochondrial", "PON-mt-tRNA mt-tRNA variant scores"],
              ["hg38_gnomad_constraint.txt",            "Constraint",    "gnomAD gene constraint - pLI and o/e scores"],
            ]}
          />

          <H3 id="db-index">Build binary indices</H3>
          <P>
            Convert filter databases to the binary <Code>.vnidx</Code> format before running
            annotation. This step eliminates per-run memory loading and reduces lookup
            time by 3-5x. Run once per database after downloading.
          </P>
          <Shell title="terminal">
{`# Convert each filter database to .vnidx (run once per database)
varnova convert --input humandb/hg38_gnomad41_exome.txt   --output humandb/hg38_gnomad41_exome.vnidx
varnova convert --input humandb/hg38_gnomad41_genome.txt  --output humandb/hg38_gnomad41_genome.vnidx
varnova convert --input humandb/hg38_clinvar_20260606.txt --output humandb/hg38_clinvar_20260606.vnidx
varnova convert --input humandb/hg38_avsnp151.txt         --output humandb/hg38_avsnp151.vnidx
varnova convert --input humandb/hg38_dbnsfp47a.txt        --output humandb/hg38_dbnsfp47a.vnidx
varnova convert --input humandb/hg38_gnomad_sv.txt        --output humandb/hg38_gnomad_sv.vnidx
varnova convert --input humandb/hg38_dgv.txt              --output humandb/hg38_dgv.vnidx
varnova convert --input humandb/hg38_mitomap_disease.txt  --output humandb/hg38_mitomap_disease.vnidx
varnova convert --input humandb/hg38_hmtdb.txt            --output humandb/hg38_hmtdb.vnidx
varnova convert --input humandb/hg38_mitotip.txt          --output humandb/hg38_mitotip.vnidx

# Use .vnidx files identically to .txt in all commands
varnova table \\
  -i patient.vcf \\
  --gene-db   humandb/hg38_refGene.txt \\
  --filter-db humandb/hg38_gnomad41_exome.vnidx \\
  --filter-db humandb/hg38_clinvar_20260606.vnidx \\
  --label gnomAD_AF --label ClinVar \\
  -o out.tsv`}
          </Shell>

          {/* ── CMD GENE ─────────────────────────────────────────── */}
          <H2 id="cmd-gene">Command: varnova gene</H2>

          <P>
            Annotates every variant in the input VCF with gene-based functional
            consequences. No filter databases required.
          </P>

          <Table
            headers={["Flag", "Type", "Description"]}
            rows={[
              ["-i / --input",         "path",  "Input VCF (use - for stdin)"],
              ["-d / --db",            "path",  "Gene database (hg38_refGene.txt)"],
              ["-o / --output",        "path",  "Output TSV (default: stdout)"],
              ["-t / --threads",       "int",   "Thread count (default: all cores)"],
              ["--splicing-threshold", "int",   "bp from exon boundary for splicing calls (default: 2)"],
              ["-v",                   "flag",  "Verbose progress output"],
            ]}
          />

          <Shell title="terminal">
{`# Annotate with Ensembl genes on 8 threads
varnova gene \\
  -i cohort.vcf \\
  -d humandb/hg38_ensGene.txt \\
  -o out.tsv \\
  -t 8 -v

# Stream to stdout, pipe to grep to keep only stopgain variants
varnova gene -i patient.vcf -d humandb/hg38_refGene.txt | grep stopgain`}
          </Shell>

          {/* ── CMD TABLE ─────────────────────────────────────────── */}
          <H2 id="cmd-table">Command: varnova table</H2>

          <P>
            The primary command for clinical annotation. Runs gene annotation plus
            any number of filter database lookups in a single parallel pass.
          </P>

          <Table
            headers={["Flag", "Type", "Description"]}
            rows={[
              ["-i / --input",    "path(s)", "Input VCF(s) - repeat for multiple files"],
              ["--gene-db",       "path",    "Gene database (required)"],
              ["--filter-db",     "path",    "Filter DB - repeat for each database"],
              ["--label",         "string",  "Column label for each --filter-db (in order)"],
              ["--db-columns",    "list",    "Specific columns to extract per filter DB"],
              ["--phenotype",     "string",  "HPO terms or free text for phenotype scoring"],
              ["--mode",          "enum",    "germline (default) or somatic"],
              ["--tumor-sample",  "string",  "Sample ID of tumor column (somatic mode)"],
              ["-t / --threads",  "int",     "Thread count (default: all cores)"],
              ["-o / --output",   "path",    "Output TSV"],
            ]}
          />

          <Note>
            Always pair <Code>--filter-db</Code> and <Code>--label</Code> flags in the
            same order. If <Code>--label</Code> is omitted the filename stem is used as
            the column header.
          </Note>

          {/* ── CMD FILTER ────────────────────────────────────────── */}
          <H2 id="cmd-filter">Command: varnova filter</H2>

          <P>
            Looks up variants in a single filter database and outputs matching rows.
            Useful for quick one-off queries against gnomAD, ClinVar, or dbSNP.
          </P>

          <Shell title="terminal">
{`# Look up variants in ClinVar only
varnova filter \\
  -i patient.vcf \\
  --db humandb/hg38_clinvar_20260606.vnidx \\
  --label ClinVar \\
  -o clinvar_hits.tsv`}
          </Shell>

          {/* ── CMD DOWNLOAD ──────────────────────────────────────── */}
          <H2 id="cmd-download">Command: varnova download</H2>

          <P>
            Downloads annotation databases directly from UCSC, NCBI, gnomAD, MITOMAP,
            and COSMIC. Database files are written to the specified output directory and
            are ready for use without any conversion step for the first run.
          </P>

          <Shell title="terminal">
{`# List all available databases for a given genome build
varnova download --list --build hg38

# Download a single database
varnova download \\
  --build   hg38 \\
  --db      clinvar_20260606 \\
  --outdir  ~/humandb`}
          </Shell>

          {/* ── EXAMPLES ─────────────────────────────────────────── */}
          <div className="mt-14 mb-6 pb-4 border-b border-ink/6">
            <p className="text-xs font-bold tracking-[0.2em] uppercase text-teal mb-1">Real-World Examples</p>
            <p className="text-sm text-ink/50">End-to-end workflows for common clinical and research scenarios.</p>
          </div>

          {/* Exome */}
          <H2 id="ex-exome">Clinical Exome Sequencing</H2>

          <P>
            A patient presents with a suspected rare Mendelian disorder. You have a VCF
            from whole-exome sequencing and need to annotate variants, apply population
            frequency filters, run ACMG classification, and rank candidates by phenotype.
          </P>

          <Shell title="Step 1 - Full annotation with all clinical databases">
{`varnova table \\
  -i patient_HG002.vcf \\
  --gene-db   humandb/hg38_refGene.txt \\
  --filter-db humandb/hg38_gnomad41_exome.vnidx \\
  --filter-db humandb/hg38_gnomad41_genome.vnidx \\
  --filter-db humandb/hg38_clinvar_20260606.vnidx \\
  --filter-db humandb/hg38_avsnp151.vnidx \\
  --filter-db humandb/hg38_dbnsfp47a.vnidx \\
  --filter-db humandb/hg38_gnomad_constraint.txt \\
  --label gnomAD_exome_AF \\
  --label gnomAD_genome_AF \\
  --label ClinVar \\
  --label rsID \\
  --label dbNSFP \\
  --label gnomAD_pLI \\
  -o results/patient_annotated.tsv \\
  -t 16 -v`}
          </Shell>

          <Shell title="Step 2 - Filter for rare, damaging variants">
{`# Retain: gnomAD exome AF < 0.001 and high-impact functional class
awk -F'\\t' 'NR==1 || (
  ($9 < 0.001 || $9 == ".") &&
  $3 ~ /stopgain|frameshift|splicing|nonsynonymous_SNV/
)' results/patient_annotated.tsv > results/candidates.tsv

wc -l results/candidates.tsv
# 47 candidate variants`}
          </Shell>

          <Shell title="Step 3 - Add phenotype scoring">
{`# Rank candidates by gene-phenotype relevance using HPO matching
varnova table \\
  -i patient_HG002.vcf \\
  --gene-db   humandb/hg38_refGene.txt \\
  --filter-db humandb/hg38_gnomad41_exome.vnidx \\
  --filter-db humandb/hg38_clinvar_20260606.vnidx \\
  --filter-db humandb/hg38_dbnsfp47a.vnidx \\
  --filter-db humandb/hg38_gnomad_constraint.txt \\
  --label gnomAD_AF --label ClinVar --label dbNSFP --label pLI \\
  --phenotype "intellectual disability, seizures, hypotonia" \\
  -o results/phenotype_ranked.tsv -t 16`}
          </Shell>

          <P>
            Output includes <Code>PHENO_SCORE</Code> and <Code>PHENO_RANK</Code> columns
            that rank variants by gene-to-phenotype relevance using HPO term matching.
            ACMG classification appears in the <Code>ACMG</Code> column automatically.
          </P>

          {/* Rare disease cohort */}
          <H2 id="ex-rare">Rare Disease Cohort</H2>

          <P>
            You have 50 patients with a shared phenotype and need to annotate all samples
            efficiently. VarNova accepts multiple VCF files in a single command: all
            databases are loaded once and reused across every sample.
          </P>

          <Shell title="Annotate all 50 samples in one pass">
{`varnova table \\
  -i samples/*.vcf \\
  --gene-db   humandb/hg38_refGene.txt \\
  --filter-db humandb/hg38_gnomad41_genome.vnidx \\
  --filter-db humandb/hg38_clinvar_20260606.vnidx \\
  --filter-db humandb/hg38_avsnp151.vnidx \\
  --filter-db humandb/hg38_dbnsfp47a.vnidx \\
  --filter-db humandb/hg38_gnomad_constraint.txt \\
  --label gnomAD_genome_AF \\
  --label ClinVar \\
  --label rsID \\
  --label dbNSFP \\
  --label pLI \\
  --phenotype "cardiomyopathy, heart failure, dilated" \\
  -o results/cohort_annotated.tsv \\
  -t 32 -v

# Output: one TSV with a SAMPLE column prepended to each row`}
          </Shell>

          <Warn>
            For cohorts larger than 200 samples, ensure all filter databases have been
            converted to <Code>.vnidx</Code> format first. This avoids repeated loading
            and reduces per-sample annotation time significantly.
          </Warn>

          {/* Somatic */}
          <H2 id="ex-somatic">Somatic Tumor Analysis</H2>

          <P>
            Annotating tumor VCFs from MuTect2 or Strelka2. VarNova somatic mode
            automatically adds <Code>TUMOR_VAF</Code>, <Code>GERMLINE_FILTER</Code>, and{" "}
            <Code>VICC_TIER</Code> columns to every output row.
          </P>

          <Shell title="Tumor-only annotation">
{`varnova table \\
  -i tumor_sample.vcf \\
  --mode somatic \\
  --gene-db   humandb/hg38_refGene.txt \\
  --filter-db humandb/hg38_gnomad41_exome.vnidx \\
  --filter-db humandb/hg38_clinvar_20260606.vnidx \\
  --filter-db humandb/hg38_Cosmic_GenomeScreensMutant_v100.txt \\
  --filter-db humandb/hg38_avsnp151.vnidx \\
  --filter-db humandb/hg38_dbnsfp47a.vnidx \\
  --label gnomAD_AF \\
  --label ClinVar \\
  --label COSMIC \\
  --label rsID \\
  --label dbNSFP \\
  -o results/tumor_annotated.tsv \\
  -t 16 -vv`}
          </Shell>

          <Shell title="Tumor-normal paired annotation">
{`# Specify which VCF sample column is the tumor
varnova table \\
  -i tumor_normal_pair.vcf \\
  --mode somatic \\
  --tumor-sample TUMOR_SAMPLE_ID \\
  --gene-db   humandb/hg38_refGene.txt \\
  --filter-db humandb/hg38_gnomad41_exome.vnidx \\
  --filter-db humandb/hg38_clinvar_20260606.vnidx \\
  --filter-db humandb/hg38_Cosmic_GenomeScreensMutant_v100.txt \\
  --filter-db humandb/hg38_dbnsfp47a.vnidx \\
  --label gnomAD_AF --label ClinVar --label COSMIC --label dbNSFP \\
  -o results/paired_annotated.tsv -t 16`}
          </Shell>

          {/* Mitochondrial */}
          <H2 id="ex-mt">Mitochondrial Disease</H2>

          <P>
            VarNova has a dedicated mitochondrial annotation engine that cross-references
            MITOMAP, HmtDB, MitoTIP, and PON-mt-tRNA with haplogroup-aware context.
            Mitochondrial variants are detected automatically by chromosome (chrM or MT).
          </P>

          <Shell title="Annotate mitochondrial variants">
{`# mtDNA VCF from whole-genome or mito-capture sequencing
varnova table \\
  -i mito_patient.vcf \\
  --gene-db   humandb/hg38_refGene.txt \\
  --filter-db humandb/hg38_mitomap_disease.vnidx \\
  --filter-db humandb/hg38_mitomap_freq.vnidx \\
  --filter-db humandb/hg38_hmtdb.vnidx \\
  --filter-db humandb/hg38_mitotip.vnidx \\
  --filter-db humandb/hg38_pon_mtrna.txt \\
  --filter-db humandb/hg38_gnomad41_genome.vnidx \\
  --label MITOMAP_Disease \\
  --label MITOMAP_Freq \\
  --label HmtDB_Freq \\
  --label MitoTIP_Score \\
  --label PON_mt_tRNA \\
  --label gnomAD_MT_AF \\
  -o results/mt_annotated.tsv -v`}
          </Shell>

          <P>
            Output includes <Code>HETEROPLASMY</Code> and <Code>HAPLOGROUP_CONTEXT</Code>{" "}
            columns in addition to all standard filter database columns. ACMG
            mitochondrial-specific criteria are applied automatically.
          </P>

          {/* OUTPUT FORMAT */}
          <H2 id="output-format">Output Columns</H2>

          <P>
            VarNova outputs tab-delimited TSV. The base columns below are always present.
            One additional column is appended per <Code>--filter-db</Code> supplied.
          </P>

          <Table
            headers={["Column", "Example", "Description"]}
            rows={[
              ["CHROM",        "7",                                              "Chromosome (no chr prefix)"],
              ["START",        "117548628",                                      "Start position, 1-based"],
              ["END",          "117548628",                                      "End position, 1-based"],
              ["REF",          "G",                                              "Reference allele"],
              ["ALT",          "A",                                              "Alternate allele"],
              ["FUNC",         "nonsynonymous_SNV",                              "Functional consequence class"],
              ["GENE",         "CFTR",                                           "Gene symbol"],
              ["DETAIL",       "NM_000492:exon11:c.1521_1523delCTT:p.Phe508del","Transcript-level HGVS detail"],
              ["HGVS_C",       "c.1521_1523delCTT",                             "Coding HGVS notation"],
              ["HGVS_P",       "p.Phe508del",                                   "Protein HGVS notation"],
              ["ACMG",         "Pathogenic",                                    "ACMG/AMP 2015 classification"],
              ["ACMG_EVIDENCE","PVS1,PM2,PP3",                                  "Individual ACMG evidence codes"],
              ["gnomAD_AF",    "0.000031",                                      "Allele frequency (per filter-db)"],
              ["ClinVar",      "Pathogenic/Likely_pathogenic",                  "ClinVar significance (per filter-db)"],
            ]}
          />

          {/* FUNCTIONAL CLASSES */}
          <H2 id="func-classes">Functional Classes</H2>

          <P>
            The <Code>FUNC</Code> column assigns one of the following consequence types,
            ordered by decreasing severity:
          </P>

          <Table
            headers={["FUNC value", "Description"]}
            rows={[
              ["frameshift_insertion",   "Insertion shifts the reading frame"],
              ["frameshift_deletion",    "Deletion shifts the reading frame"],
              ["frameshift_block_subst", "Block substitution causing frame shift"],
              ["stopgain",              "Premature stop codon introduced"],
              ["stoploss",              "Stop codon removed"],
              ["startloss",             "Start codon (ATG) disrupted"],
              ["nonsynonymous_SNV",      "Missense - amino acid change"],
              ["splicing",              "Within 2 bp of an exon boundary"],
              ["synonymous_SNV",        "Silent - same amino acid"],
              ["UTR5",                  "5-prime untranslated region"],
              ["UTR3",                  "3-prime untranslated region"],
              ["intronic",              "Within an intron"],
              ["ncRNA",                 "Non-coding RNA gene"],
              ["upstream",              "Within 1 kb of transcript start"],
              ["downstream",            "Within 300 bp of transcript end"],
              ["intergenic",            "Between genes"],
            ]}
          />

          {/* ACMG */}
          <H2 id="acmg">ACMG / AMP Classification</H2>

          <P>
            VarNova implements all 54 criteria from the ACMG/AMP 2015 guidelines
            (Richards et al., Genetics in Medicine). Classification is computed
            automatically as part of every annotation run.
          </P>

          <Table
            headers={["Class", "Criteria met", "Clinical interpretation"]}
            rows={[
              ["Pathogenic",        "PVS1 + PS1-2 or PVS1 + PM1-2 + PP3-5", "Disease-causing with strong evidence"],
              ["Likely Pathogenic", "PVS1 + PM1 or PS1 + PM1-2",             "Likely disease-causing"],
              ["Uncertain (VUS)",   "Conflicting or insufficient evidence",   "Requires further investigation"],
              ["Likely Benign",     "BS1 + BP4-6 or BP1-2 + BS4",            "Unlikely to be pathogenic"],
              ["Benign",            "BA1 or BS1 + BS2",                       "Not disease-causing"],
            ]}
          />

          <Note>
            ACMG classification appears in the <Code>ACMG</Code> column. Individual
            evidence codes such as <Code>PVS1</Code> and <Code>PM2</Code> are available
            in the <Code>ACMG_EVIDENCE</Code> column.
          </Note>

          {/* Footer */}
          <div className="mt-20 pt-8 border-t border-ink/6 flex flex-wrap items-center justify-between gap-4">
            <div>
              <p className="text-xs font-black text-ink">VarNova</p>
              <p className="text-xs text-ink/35 mt-0.5">High-performance genomic variant annotator</p>
            </div>
            <div className="flex gap-4 text-xs text-ink/40">
              <Link href="/" className="hover:text-ink transition-colors">Home</Link>
              <a href="https://github.com/imrobintomar/VarNova_Private" className="hover:text-ink transition-colors">GitHub</a>
            </div>
          </div>

        </main>

        <div className="hidden xl:block w-48 flex-shrink-0" />
      </div>
    </div>
  );
}
