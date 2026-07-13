"use client";

import { motion } from "motion/react";
import { useState } from "react";

const CODE_BLOCKS = [
  {
    label: "Install",
    lang: "bash",
    code: `# Build from source (requires Rust 1.75+)
git clone https://github.com/your-org/varnova
cd varnova
cargo build --release -p varnova

# Binary at ./target/release/varnova`,
  },
  {
    label: "Annotate",
    lang: "bash",
    code: `# Annotate a VCF — SNV, SV, and MT variants in one pass
varnova table \\
  --input  sample.vcf \\
  --gene-db /path/to/hg38_refGene.txt \\
  --threads 24 \\
  -o annotated.tsv`,
  },
  {
    label: "Output",
    lang: "tsv",
    code: `Chr  Start  Ref  Alt  Func.refGene  Gene     ExonicFunc  HGVS.c         ACMG
chr1 69511  A    G    exonic        OR4F5    synonymous  c.421A>G       Benign
chr7 117548 G    A    exonic        CFTR     missense    c.1521_1523del Pathogenic`,
  },
];

function CopyButton({ text }: { text: string }) {
  const [copied, setCopied] = useState(false);
  return (
    <button
      onClick={() => {
        navigator.clipboard.writeText(text);
        setCopied(true);
        setTimeout(() => setCopied(false), 1800);
      }}
      className="text-xs font-medium px-3 py-1 rounded-md bg-cream/10 text-cream/60 hover:bg-cream/20 hover:text-cream/90 transition-all"
    >
      {copied ? "Copied!" : "Copy"}
    </button>
  );
}

export default function InstallSection() {
  const [active, setActive] = useState(0);

  return (
    <section id="install" className="py-28 bg-void text-cream">
      <div className="max-w-4xl mx-auto px-6">
        <motion.div
          initial={{ opacity: 0, y: 24 }}
          whileInView={{ opacity: 1, y: 0 }}
          viewport={{ once: true, margin: "-80px" }}
          transition={{ duration: 0.6 }}
          className="text-center mb-14"
        >
          <span className="text-xs font-semibold tracking-widest uppercase text-teal mb-3 block">
            Get Started
          </span>
          <h2 className="text-4xl md:text-5xl font-black tracking-tight text-balance">
            Up and running in minutes
          </h2>
          <p className="mt-4 text-cream/50 max-w-lg mx-auto">
            VarNova compiles to a single self-contained binary. No runtime dependencies,
            no containers required.
          </p>
        </motion.div>

        {/* Tab switcher */}
        <div className="flex gap-1 p-1 bg-cream/8 rounded-xl mb-6 w-fit mx-auto">
          {CODE_BLOCKS.map((block, i) => (
            <button
              key={block.label}
              onClick={() => setActive(i)}
              className={`px-5 py-2 rounded-lg text-sm font-medium transition-all ${
                active === i
                  ? "bg-teal text-void shadow"
                  : "text-cream/50 hover:text-cream/80"
              }`}
            >
              {block.label}
            </button>
          ))}
        </div>

        {/* Code block */}
        <motion.div
          key={active}
          initial={{ opacity: 0, y: 8 }}
          animate={{ opacity: 1, y: 0 }}
          transition={{ duration: 0.3 }}
          className="rounded-xl border border-cream/10 overflow-hidden bg-[#0D0F1A]"
        >
          {/* Terminal chrome */}
          <div className="flex items-center justify-between px-5 py-3 border-b border-cream/8">
            <div className="flex gap-1.5">
              <span className="w-3 h-3 rounded-full bg-red-500/60" />
              <span className="w-3 h-3 rounded-full bg-amber-500/60" />
              <span className="w-3 h-3 rounded-full bg-green-500/60" />
            </div>
            <CopyButton text={CODE_BLOCKS[active].code} />
          </div>

          {/* Code content */}
          <pre className="p-6 text-sm leading-relaxed overflow-x-auto">
            <code className="text-cream/80 font-mono">
              {CODE_BLOCKS[active].code.split("\n").map((line, i) => (
                <div key={i} className="whitespace-pre">
                  {line.startsWith("#") ? (
                    <span className="text-teal/60">{line}</span>
                  ) : line.startsWith("varnova") || line.startsWith("cd ") || line.startsWith("git ") || line.startsWith("cargo ") ? (
                    <span className="text-cream">{line}</span>
                  ) : (
                    line
                  )}
                </div>
              ))}
            </code>
          </pre>
        </motion.div>

        {/* Requirements note */}
        <p className="mt-5 text-center text-xs text-cream/30">
          Requires Rust 1.75+ · Linux / macOS · 8 GB RAM recommended for large VCFs
        </p>
      </div>
    </section>
  );
}
