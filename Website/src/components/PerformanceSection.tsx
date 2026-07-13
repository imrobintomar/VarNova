"use client";

import { motion, useInView } from "motion/react";
import { useRef } from "react";

const TOOLS = [
  { name: "VarNova", vps: 993000, color: "#020229", highlight: true },
  { name: "SnpEff", vps: 48000, color: "#4A4745", highlight: false },
  { name: "VEP", vps: 19000, color: "#4A4745", highlight: false },
  { name: "ANNOVAR", vps: 11000, color: "#4A4745", highlight: false },
];

const MAX = TOOLS[0].vps;

function Bar({
  tool,
  animate,
  index,
}: {
  tool: (typeof TOOLS)[0];
  animate: boolean;
  index: number;
}) {
  const pct = (tool.vps / MAX) * 100;
  const formatted =
    tool.vps >= 1000
      ? `${Math.round(tool.vps / 1000).toLocaleString()}K`
      : tool.vps.toLocaleString();

  return (
    <div className="flex items-center gap-4">
      <span
        className="text-sm font-semibold w-20 text-right flex-shrink-0"
        style={{ color: tool.highlight ? "#020229" : "#4A4745" }}
      >
        {tool.name}
      </span>
      <div className="flex-1 h-10 bg-surface rounded-lg overflow-hidden relative">
        <motion.div
          className="h-full rounded-lg flex items-center justify-end pr-3"
          style={{ backgroundColor: tool.color, width: animate ? `${pct}%` : "0%" }}
          initial={{ width: "0%" }}
          animate={animate ? { width: `${pct}%` } : { width: "0%" }}
          transition={{
            delay: 0.2 + index * 0.12,
            duration: 0.85,
            ease: [0.22, 1, 0.36, 1],
          }}
        >
          {pct > 18 && (
            <span className="text-xs font-bold text-cream font-mono">
              {formatted} var/s
            </span>
          )}
        </motion.div>
        {pct <= 18 && (
          <span
            className="absolute left-full ml-2 top-1/2 -translate-y-1/2 text-xs font-bold font-mono"
            style={{ color: tool.color }}
          >
            {formatted}
          </span>
        )}
      </div>
    </div>
  );
}

export default function PerformanceSection() {
  const ref = useRef<HTMLDivElement>(null);
  const inView = useInView(ref, { once: true, margin: "-100px" });

  return (
    <section id="performance" className="py-28 bg-cream">
      <div className="max-w-5xl mx-auto px-6">
        <motion.div
          initial={{ opacity: 0, y: 24 }}
          whileInView={{ opacity: 1, y: 0 }}
          viewport={{ once: true, margin: "-80px" }}
          transition={{ duration: 0.6 }}
          className="text-center mb-16"
        >
          <span className="text-xs font-semibold tracking-widest uppercase text-teal mb-3 block">
            Performance
          </span>
          <h2 className="text-4xl md:text-5xl font-black text-ink tracking-tight text-balance">
            Orders of magnitude faster
          </h2>
          <p className="mt-4 text-ink-muted max-w-lg mx-auto">
            Gene annotation on 27.9M real GIAB variants, 24 threads, mean of 3 replicates.
          </p>
        </motion.div>

        <div ref={ref} className="flex flex-col gap-4">
          {TOOLS.map((tool, i) => (
            <Bar key={tool.name} tool={tool} animate={inView} index={i} />
          ))}
        </div>

        <motion.p
          initial={{ opacity: 0 }}
          whileInView={{ opacity: 1 }}
          viewport={{ once: true }}
          transition={{ delay: 0.8, duration: 0.5 }}
          className="mt-6 text-xs text-ink-muted text-center"
        >
          Benchmark: GIAB HG001–HG007 merged (27,998,867 variants) · GRCh38 · Gene annotation only ·
          Intel Xeon / AMD EPYC · Linux
        </motion.p>

        {/* Speedup callout */}
        <div className="mt-14 grid sm:grid-cols-3 gap-5">
          {[
            { vs: "ANNOVAR", mult: "90×", label: "faster" },
            { vs: "VEP", mult: "52×", label: "faster" },
            { vs: "SnpEff", mult: "21×", label: "faster" },
          ].map((c, i) => (
            <motion.div
              key={c.vs}
              initial={{ opacity: 0, y: 16 }}
              whileInView={{ opacity: 1, y: 0 }}
              viewport={{ once: true }}
              transition={{ delay: 0.5 + i * 0.1, duration: 0.4 }}
              className="rounded-xl border border-teal/20 bg-navy/4 p-6 text-center"
            >
              <span className="text-4xl font-black text-navy tracking-tighter">
                {c.mult}
              </span>
              <p className="text-sm text-ink-muted mt-1">
                <span className="font-semibold text-ink">{c.label}</span> than {c.vs}
              </p>
            </motion.div>
          ))}
        </div>
      </div>
    </section>
  );
}
