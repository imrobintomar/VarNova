"use client";

import { motion } from "motion/react";

const FEATURES = [
  {
    eyebrow: "Speed",
    title: "993,000 variants/second",
    desc: "Rust's zero-cost abstractions and parallel rayon dispatch give VarNova 10–40× the throughput of ANNOVAR and VEP on equivalent hardware.",
    metric: "~28M GIAB variants in < 30s",
  },
  {
    eyebrow: "Accuracy",
    title: "HGVS + ACMG Classification",
    desc: "Full HGVS c./p./n. nomenclature generated from first principles. ACMG/AMP 2015 evidence-based pathogenicity scoring built-in.",
    metric: "> 99% ClinVar gene concordance",
  },
  {
    eyebrow: "Completeness",
    title: "Unified output, every variant type",
    desc: "A single command handles SNV/Indel, structural variants, and mitochondrial variants. TSV, JSON, and HTML report formats.",
    metric: "4 output formats",
  },
  {
    eyebrow: "Databases",
    title: "Population + clinical databases",
    desc: "gnomAD v4, ClinVar, COSMIC, SpliceAI, EVE, CADD, MITOMAP, HmtDB, MitImpact, DECIPHER, gnomAD-SV — pre-indexed for instant lookup.",
    metric: "15+ databases",
  },
  {
    eyebrow: "Scalability",
    title: "Linear thread scaling",
    desc: "VarNova scales nearly linearly from 1 to 24 threads. Designed for HPC environments, cloud spot instances, and laptop-scale clinical analysis alike.",
    metric: "1 → 24 threads, near-linear",
  },
  {
    eyebrow: "Reproducibility",
    title: "Deterministic, version-pinned",
    desc: "Every annotation run records database versions, tool version, and git commit hash. Identical inputs always produce identical outputs.",
    metric: "Full provenance JSON",
  },
];

export default function FeaturesSection() {
  return (
    <section id="features" className="py-28 bg-surface">
      <div className="max-w-6xl mx-auto px-6">
        <motion.div
          initial={{ opacity: 0, y: 24 }}
          whileInView={{ opacity: 1, y: 0 }}
          viewport={{ once: true, margin: "-80px" }}
          transition={{ duration: 0.6 }}
          className="text-center mb-16"
        >
          <span className="text-xs font-semibold tracking-widest uppercase text-teal mb-3 block">
            Features
          </span>
          <h2 className="text-4xl md:text-5xl font-black text-ink tracking-tight text-balance">
            Built for production genomics
          </h2>
        </motion.div>

        <div className="grid sm:grid-cols-2 lg:grid-cols-3 gap-5">
          {FEATURES.map((f, i) => (
            <motion.div
              key={f.title}
              initial={{ opacity: 0, y: 28 }}
              whileInView={{ opacity: 1, y: 0 }}
              viewport={{ once: true, margin: "-40px" }}
              transition={{ delay: i * 0.08, duration: 0.5 }}
              className="group bg-cream border border-ink/8 rounded-xl p-6 hover:border-teal/40 hover:shadow-lg hover:shadow-teal/5 transition-all duration-300"
            >
              <span className="text-xs font-semibold tracking-widest uppercase text-teal mb-3 block">
                {f.eyebrow}
              </span>
              <h3 className="font-bold text-ink text-lg mb-2 leading-snug">{f.title}</h3>
              <p className="text-sm text-ink-muted leading-relaxed mb-4">{f.desc}</p>
              <div className="flex items-center gap-2">
                <span className="w-1.5 h-1.5 rounded-full bg-teal" />
                <span className="text-xs font-medium text-navy">{f.metric}</span>
              </div>
            </motion.div>
          ))}
        </div>
      </div>
    </section>
  );
}
