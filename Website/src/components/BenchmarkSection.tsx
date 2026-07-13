"use client";

import { useRef } from "react";
import { motion, useInView } from "motion/react";

/* ── Data ────────────────────────────────────────────────────────── */
const MAX_SPEED = 993000;

const TOOLS = [
  {
    name: "VarNova",
    highlight: true,
    speed: 993000,
    speedLabel: "993K",
    badge: "This Tool",
    features: [
      { label: "Full HGVS - c./p./n. notation",      status: "full"    },
      { label: "ACMG/AMP 2015 - 54 rules built-in",  status: "full"    },
      { label: "SV engine - DEL/INS/DUP/INV/BND",    status: "full"    },
      { label: "Mitochondrial - MITOMAP + HmtDB",    status: "full"    },
      { label: "Zero dependencies - static binary",  status: "full"    },
      { label: "Native multi-threaded processing",   status: "full"    },
      { label: "GIAB validated - 28M variants",      status: "full"    },
    ],
  },
  {
    name: "ANNOVAR",
    highlight: false,
    speed: 11000,
    speedLabel: "~11K",
    badge: null,
    features: [
      { label: "No HGVS support",           status: "none" },
      { label: "No ACMG classification",    status: "none" },
      { label: "SNV / Indel only",          status: "none" },
      { label: "No mitochondrial support",  status: "none" },
      { label: "Requires Perl runtime",     status: "none" },
      { label: "Single-threaded only",      status: "none" },
      { label: "Not GIAB validated",        status: "none" },
    ],
  },
  {
    name: "VEP",
    highlight: false,
    speed: 19000,
    speedLabel: "~19K",
    badge: null,
    features: [
      { label: "HGVS c./p. - partial",       status: "full"    },
      { label: "ACMG via plugin only",        status: "partial" },
      { label: "Limited SV support",          status: "partial" },
      { label: "No mitochondrial support",    status: "none"    },
      { label: "Requires Perl + Ensembl DB",  status: "none"    },
      { label: "Fork-based parallelism",      status: "partial" },
      { label: "Not GIAB validated",          status: "none"    },
    ],
  },
  {
    name: "SnpEff",
    highlight: false,
    speed: 47000,
    speedLabel: "~47K",
    badge: null,
    features: [
      { label: "Non-standard notation only", status: "none" },
      { label: "No ACMG classification",     status: "none" },
      { label: "SNV / Indel only",           status: "none" },
      { label: "No mitochondrial support",   status: "none" },
      { label: "Requires Java (JVM)",        status: "none" },
      { label: "Single-threaded only",       status: "none" },
      { label: "Not GIAB validated",         status: "none" },
    ],
  },
];

/* ── Clean SVG status icons (no colored circles) ─────────────────── */
function StatusIcon({ status }: { status: string }) {
  if (status === "full") return (
    <svg width="14" height="14" viewBox="0 0 14 14" fill="none" className="mt-0.5 flex-shrink-0">
      <path d="M2.5 7.5 5 10l6.5-6.5" stroke="#10b981" strokeWidth="1.75" strokeLinecap="round" strokeLinejoin="round" />
    </svg>
  );
  if (status === "partial") return (
    <svg width="14" height="14" viewBox="0 0 14 14" fill="none" className="mt-0.5 flex-shrink-0">
      <path d="M3.5 7h7" stroke="#f59e0b" strokeWidth="1.75" strokeLinecap="round" />
    </svg>
  );
  return (
    <svg width="14" height="14" viewBox="0 0 14 14" fill="none" className="mt-0.5 flex-shrink-0 text-ink/20">
      <path d="M4.5 4.5 9.5 9.5M9.5 4.5 4.5 9.5" stroke="currentColor" strokeWidth="1.5" strokeLinecap="round" />
    </svg>
  );
}

/* ────────────────────────────────────────────────────────────────── */
export default function BenchmarkSection() {
  const ref = useRef<HTMLDivElement>(null);
  const inView = useInView(ref, { once: true, margin: "-10%" });

  return (
    <section id="benchmark" ref={ref} className="py-24 bg-white overflow-hidden">
      <div className="max-w-6xl mx-auto px-6">

        {/* Header */}
        <motion.div
          initial={{ opacity: 0, y: 20 }}
          animate={inView ? { opacity: 1, y: 0 } : {}}
          transition={{ duration: 0.6 }}
          className="mb-10"
        >
          <p className="text-xs font-bold tracking-[0.2em] uppercase text-teal mb-3">Benchmarks</p>
          <div className="flex flex-col md:flex-row md:items-end md:justify-between gap-4">
            <h2 className="text-5xl font-black tracking-tight text-ink leading-none">
              How We Compare
            </h2>
            <p className="text-ink-muted text-sm max-w-sm md:text-right leading-relaxed">
              Benchmarked against the leading annotation tools on identical
              hardware using GIAB whole-genome data.
            </p>
          </div>
        </motion.div>

        {/* Speed callout */}
        <motion.div
          initial={{ opacity: 0, y: 16 }}
          animate={inView ? { opacity: 1, y: 0 } : {}}
          transition={{ duration: 0.6, delay: 0.1 }}
          className="rounded-2xl bg-teal/5 border border-teal/20 px-6 py-5 mb-6 flex flex-wrap items-center gap-6 justify-between"
        >
          <div>
            <p className="text-2xl font-black text-teal">90× faster than ANNOVAR</p>
            <p className="text-sm text-ink-muted mt-0.5">
              Processing 993,000 variants / second - AMD EPYC 7763, 64-thread
            </p>
          </div>
          <div className="flex gap-5">
            {TOOLS.map((t, i) => (
              <div key={t.name} className="text-center min-w-[52px]">
                <p className={`text-base font-black tabular-nums ${t.highlight ? "text-teal" : "text-ink/35"}`}>
                  {t.speedLabel}
                </p>
                <p className="text-[10px] text-ink-muted mb-1.5">{t.name}</p>
                <div className="w-full h-1 bg-ink/8 rounded-full overflow-hidden">
                  <motion.div
                    className="h-full rounded-full"
                    style={{ backgroundColor: t.highlight ? "#020229" : "#cbd5e1" }}
                    initial={{ width: 0 }}
                    animate={inView ? { width: `${Math.max((t.speed / MAX_SPEED) * 100, 4)}%` } : {}}
                    transition={{ duration: 0.9, delay: 0.35 + i * 0.08, ease: [0.22, 1, 0.36, 1] }}
                  />
                </div>
              </div>
            ))}
          </div>
        </motion.div>

        {/* Tool cards */}
        <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4">
          {TOOLS.map((tool, i) => (
            <motion.div
              key={tool.name}
              initial={{ opacity: 0, y: 28 }}
              animate={inView ? { opacity: 1, y: 0 } : {}}
              transition={{ duration: 0.55, delay: 0.2 + i * 0.09, ease: [0.22, 1, 0.36, 1] }}
              className={`rounded-2xl overflow-hidden flex flex-col ${
                tool.highlight
                  ? "border-2 border-teal/40 shadow-lg shadow-teal/8"
                  : "border border-ink/8 shadow-sm"
              }`}
            >
              {/* Header */}
              <div className={`px-5 pt-5 pb-4 ${tool.highlight ? "bg-teal/[0.04]" : "bg-[#FAFAF8]"}`}>
                {tool.badge && (
                  <span className="inline-block text-[9px] font-bold tracking-[0.2em] uppercase text-teal bg-teal/10 px-2 py-0.5 rounded mb-2">
                    {tool.badge}
                  </span>
                )}
                <h3 className={`text-base font-black ${tool.highlight ? "text-ink" : "text-ink/45"}`}>
                  {tool.name}
                </h3>
                <div className="mt-3 mb-2">
                  <span className={`text-3xl font-black tabular-nums ${tool.highlight ? "text-ink" : "text-ink/40"}`}>
                    {tool.speedLabel}
                  </span>
                  <span className="text-xs text-ink-muted ml-1.5">vars / sec</span>
                </div>
                <div className="h-1.5 bg-ink/8 rounded-full overflow-hidden">
                  <motion.div
                    className="h-full rounded-full"
                    style={{ backgroundColor: tool.highlight ? "#020229" : "#cbd5e1" }}
                    initial={{ width: 0 }}
                    animate={inView ? { width: `${Math.max((tool.speed / MAX_SPEED) * 100, 4)}%` } : {}}
                    transition={{ duration: 0.9, delay: 0.45 + i * 0.1, ease: [0.22, 1, 0.36, 1] }}
                  />
                </div>
              </div>

              <div className={`h-px ${tool.highlight ? "bg-teal/15" : "bg-ink/6"}`} />

              {/* Features */}
              <div className="px-5 py-4 space-y-2.5 flex-1 bg-white">
                {tool.features.map((f, j) => (
                  <div key={j} className="flex items-start gap-2">
                    <StatusIcon status={f.status} />
                    <span className={`text-xs leading-snug ${
                      f.status === "full"
                        ? tool.highlight ? "text-ink/80" : "text-ink/55"
                        : f.status === "partial" ? "text-ink/45"
                        : "text-ink/25"
                    }`}>
                      {f.label}
                    </span>
                  </div>
                ))}
              </div>
            </motion.div>
          ))}
        </div>

        {/* Footer */}
        <motion.p
          initial={{ opacity: 0 }}
          animate={inView ? { opacity: 1 } : {}}
          transition={{ duration: 0.5, delay: 0.7 }}
          className="text-xs text-ink-muted mt-6 text-center"
        >
          Benchmarked on AMD EPYC 7763, 64-thread, using GIAB HG002 whole-genome VCF (~28M variants).
        </motion.p>

      </div>
    </section>
  );
}
