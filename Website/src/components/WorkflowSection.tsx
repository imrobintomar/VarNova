"use client";

import { useRef } from "react";
import { motion, useInView } from "motion/react";

/* ── Geometry ────────────────────────────────────────────────────── */
const VW = 1380, VH = 420;

// Track Y centerlines
const Ys = 145, Ymid = 232, Ym = 319;

// X stage positions
const Xi   = 90;   // Input VCF/BCF
const Xcls = 262;  // Variant Classifier
const Xeng = 492;  // Parallel engines
const Xsub = 682;  // Sub-processing nodes
const Xuni = 1062; // Unified Annotation Framework
const Xout = 1292; // Output nodes

/* ── Track paths (identical for visible lines + animateMotion) ────── */
// Bundle offset at shared nodes: snv y-3, sv y, mt y+3
const Pb = {
  snv: `M ${Xi},229 L ${Xcls},229 C ${Xcls+60},229 ${Xeng-70},${Ys} ${Xeng},${Ys} L ${Xsub},${Ys} C ${Xsub+90},${Ys} ${Xuni-90},229 ${Xuni},229 C ${Xuni+75},229 ${Xout-60},${Ys} ${Xout},${Ys}`,
  sv:  `M ${Xi},232 L ${Xcls},232 L ${Xeng},232 L ${Xsub},232 L ${Xuni},232 L ${Xout},232`,
  mt:  `M ${Xi},235 L ${Xcls},235 C ${Xcls+60},235 ${Xeng-70},${Ym} ${Xeng},${Ym} L ${Xsub},${Ym} C ${Xsub+90},${Ym} ${Xuni-90},235 ${Xuni},235 C ${Xuni+75},235 ${Xout-60},${Ym} ${Xout},${Ym}`,
};

/* ── Colors ──────────────────────────────────────────────────────── */
const CLR = {
  snv: "#10b981",
  sv:  "#3b82f6",
  mt:  "#ef4444",
  uni: "#f59e0b",
  inp: "#6366f1",
};

/* ── Section boxes ───────────────────────────────────────────────── */
const SECT_Y = 88, SECT_H = 294;
const sections = [
  { x: 22,  w: 148, n: "1", label: "INPUT" },
  { x: 180, w: 158, n: "2", label: "CLASSIFICATION" },
  { x: 348, w: 555, n: "3", label: "PARALLEL ENGINES" },
  { x: 913, w: 445, n: "4", label: "OUTPUT" },
];

/* ── Station nodes ───────────────────────────────────────────────── */
type St = { x: number; y: number; r: number; fill: string; label: string; sub?: string; above: boolean };

const stations: St[] = [
  { x: Xi,   y: Ymid, r: 22, fill: CLR.inp,   label: "Input VCF",            above: false },
  { x: Xcls, y: Ymid, r: 17, fill: "#9da3f5", label: "Variant Classifier",        above: false },
  { x: Xeng, y: Ys,   r: 14, fill: CLR.snv,   label: "SNV / Indel Engine",        above: true  },
  { x: Xeng, y: Ymid, r: 14, fill: CLR.sv,    label: "Structural Variant Engine", above: false },
  { x: Xeng, y: Ym,   r: 14, fill: CLR.mt,    label: "Mitochondrial Engine",      above: false },
  { x: Xsub, y: Ys,   r: 11, fill: CLR.snv,   label: "HGVS · ACMG",    above: true  },
  { x: Xsub, y: Ymid, r: 11, fill: CLR.sv,    label: "SV Databases", sub: "DECIPHER · gnomAD-SV",  above: false },
  { x: Xsub, y: Ym,   r: 11, fill: CLR.mt,    label: "mtDNA Databases", sub: "MITOMAP · HmtDB",    above: false },
  { x: Xuni, y: Ymid, r: 22, fill: CLR.uni,   label: "Unified Annotation", sub: "Framework",        above: false },
  { x: Xout, y: Ys,   r: 10, fill: CLR.snv,   label: "SNV TSV",                   above: true  },
  { x: Xout, y: Ymid, r: 10, fill: CLR.sv,    label: "SV TSV",                    above: false },
  { x: Xout, y: Ym,   r: 10, fill: CLR.mt,    label: "MT TSV",                    above: false },
];

/* ── Particle streams ────────────────────────────────────────────── */
const streams = [
  { id: "mp-snv", color: CLR.snv, begins: ["0s",   "3.5s", "7s"   ] },
  { id: "mp-sv",  color: CLR.sv,  begins: ["1.2s", "4.7s", "8.2s" ] },
  { id: "mp-mt",  color: CLR.mt,  begins: ["2.4s", "5.9s", "9.4s" ] },
];
const DUR = "10.5s";

const FONT = "'Helvetica Neue', Helvetica, Arial, sans-serif";

function StLabel({ s }: { s: St }) {
  const gap = 10;
  const ty = s.above ? s.y - s.r - gap : s.y + s.r + gap + 12;
  return (
    <>
      <text x={s.x} y={ty} textAnchor="middle" fill="#222" fontSize={10.5} fontFamily={FONT} fontWeight="600">{s.label}</text>
      {s.sub && <text x={s.x} y={ty + 14} textAnchor="middle" fill="#888" fontSize={9} fontFamily={FONT}>{s.sub}</text>}
    </>
  );
}

/* ────────────────────────────────────────────────────────────────── */

export default function WorkflowSection() {
  const ref = useRef<HTMLDivElement>(null);
  const inView = useInView(ref, { once: true, margin: "-15%" });

  return (
    <section id="workflow" ref={ref} className="py-24 bg-cream overflow-hidden">
      <div className="max-w-[90rem] mx-auto px-6">

        {/* Header — split layout */}
        <motion.div
          initial={{ opacity: 0, y: 20 }}
          animate={inView ? { opacity: 1, y: 0 } : {}}
          transition={{ duration: 0.6 }}
          className="flex flex-col md:flex-row md:items-end md:justify-between gap-6 mb-12"
        >
          <div>
            <p className="text-xs font-bold tracking-[0.2em] uppercase text-teal mb-3">Architecture</p>
            <h2 className="text-5xl font-black tracking-tight text-ink leading-none">
              Three-Engine<br />Dispatch
            </h2>
          </div>
          <p className="text-ink-muted max-w-sm leading-relaxed md:text-right text-sm">
            Each variant is classified on arrival and routed to a specialized engine —
            no redundant computation, no bottlenecks.
          </p>
        </motion.div>

        {/* Metro map */}
        <motion.div
          initial={{ opacity: 0, y: 24 }}
          animate={inView ? { opacity: 1, y: 0 } : {}}
          transition={{ duration: 0.7, delay: 0.25 }}
          className="w-full overflow-x-auto"
        >
          <svg
            viewBox={`0 0 ${VW} ${VH}`}
            width="100%"
            style={{ minWidth: 720, display: "block" }}
            aria-label="VarNova workflow diagram"
          >
            <defs>
              {/* Invisible motion paths — particles follow these */}
              <path id="mp-snv" d={Pb.snv} fill="none" />
              <path id="mp-sv"  d={Pb.sv}  fill="none" />
              <path id="mp-mt"  d={Pb.mt}  fill="none" />
            </defs>

            {/* Background */}
            <rect width={VW} height={VH} rx={16} fill="#EFEDE8" />

            {/* Section boxes */}
            {sections.map((s, i) => (
              <g key={i}>
                <rect x={s.x} y={SECT_Y} width={s.w} height={SECT_H} rx={8} fill="#E6E3DD" stroke="#D8D5CF" strokeWidth={1} />
                <circle cx={s.x + 11} cy={SECT_Y - 13} r={11} fill="#444" />
                <text x={s.x + 11} y={SECT_Y - 9} textAnchor="middle" fill="white" fontSize={11} fontWeight="bold" fontFamily={FONT}>{s.n}</text>
                <text x={s.x + 27} y={SECT_Y - 9} fill="#666" fontSize={13} fontWeight="bold" fontFamily={FONT}>{s.label}</text>
              </g>
            ))}

            {/* Colored track lines */}
            <path d={Pb.snv} stroke={CLR.snv} strokeWidth={4} fill="none" strokeLinecap="round" strokeLinejoin="round" />
            <path d={Pb.sv}  stroke={CLR.sv}  strokeWidth={4} fill="none" strokeLinecap="round" strokeLinejoin="round" />
            <path d={Pb.mt}  stroke={CLR.mt}  strokeWidth={4} fill="none" strokeLinecap="round" strokeLinejoin="round" />

            {/* Animated particles */}
            {streams.flatMap(({ id, color, begins }) =>
              begins.map((begin, j) => (
                <circle key={`${id}-${j}`} r={4.5} fill="white" stroke={color} strokeWidth={2} opacity={0.92}>
                  <animateMotion dur={DUR} begin={begin} repeatCount="indefinite">
                    <mpath href={`#${id}`} />
                  </animateMotion>
                </circle>
              ))
            )}

            {/* Station circles (on top of tracks) */}
            {stations.map((s, i) => (
              <g key={i}>
                <circle cx={s.x} cy={s.y} r={s.r + 5} fill="white" opacity={0.4} />
                <circle cx={s.x} cy={s.y} r={s.r}     fill={s.fill} />
                <circle cx={s.x - s.r * 0.28} cy={s.y - s.r * 0.28} r={s.r * 0.36} fill="white" opacity={0.18} />
                <StLabel s={s} />
              </g>
            ))}
          </svg>
        </motion.div>

        {/* Engine detail cards */}
        <div className="grid md:grid-cols-3 gap-5 mt-14">
          {[
            {
              color: CLR.snv,
              label: "SNV / Indel Engine",
              badge: "Small Variants",
              icon: (
                <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round">
                  <path d="M2 3h6a4 4 0 0 1 4 4v14a3 3 0 0 0-3-3H2z"/><path d="M22 3h-6a4 4 0 0 0-4 4v14a3 3 0 0 1 3-3h7z"/>
                </svg>
              ),
              items: [
                { text: "HGVS c./p./n. nomenclature" },
                { text: "ACMG/AMP 2015 classification built-in" },
                { text: "ClinVar lookup · gnomAD v4" },
                { text: "SpliceAI · EVE pathogenicity" },
              ],
            },
            {
              color: CLR.sv,
              label: "Structural Variant Engine",
              badge: "Structural Variants",
              icon: (
                <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round">
                  <polyline points="16 3 21 3 21 8"/><line x1="4" y1="20" x2="21" y2="3"/><polyline points="21 16 21 21 16 21"/><line x1="15" y1="15" x2="21" y2="21"/>
                </svg>
              ),
              items: [
                { text: "Breakpoint-aware SV annotation" },
                { text: "Gene fusions · copy-number · tandem repeats" },
                { text: "DECIPHER · gnomAD-SV databases" },
                { text: "Size-aware pathogenicity scoring" },
              ],
            },
            {
              color: CLR.mt,
              label: "Mitochondrial Engine",
              badge: "mtDNA Variants",
              icon: (
                <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round">
                  <circle cx="12" cy="12" r="10"/><path d="M8.56 2.75c4.37 6.03 6.02 9.42 8.03 17.72m2.54-15.38c-3.72 4.35-8.94 5.66-16.88 5.85m19.5 1.9c-3.5-.93-6.63-.82-8.94 0-2.58.92-5.01 2.86-7.44 6.32"/>
                </svg>
              ),
              items: [
                { text: "MITOMAP · HmtDB · MitImpact" },
                { text: "Heteroplasmy-aware interpretation" },
                { text: "Haplogroup-specific context" },
                { text: "mtDNA-specific ACMG rules" },
              ],
            },
          ].map((card, i) => (
            <motion.div
              key={i}
              initial={{ opacity: 0, y: 24 }}
              animate={inView ? { opacity: 1, y: 0 } : {}}
              transition={{ duration: 0.55, delay: 0.5 + i * 0.12, ease: [0.22, 1, 0.36, 1] }}
              whileHover={{ y: -6, transition: { duration: 0.2 } }}
              className="bg-white rounded-2xl overflow-hidden border border-ink/6 shadow-sm shadow-ink/4"
            >
              {/* Colored header */}
              <div
                className="px-6 pt-6 pb-5"
                style={{ background: `linear-gradient(135deg, ${card.color}18 0%, ${card.color}08 100%)` }}
              >
                <div className="flex items-start justify-between mb-4">
                  <div
                    className="w-10 h-10 rounded-xl flex items-center justify-center"
                    style={{ backgroundColor: card.color + "22", color: card.color }}
                  >
                    {card.icon}
                  </div>
                  <span
                    className="text-[10px] font-bold tracking-widest uppercase px-2.5 py-1 rounded-full"
                    style={{ backgroundColor: card.color + "18", color: card.color }}
                  >
                    {card.badge}
                  </span>
                </div>
                <div
                  className="w-8 h-1 rounded-full mb-3"
                  style={{ backgroundColor: card.color }}
                />
                <h3 className="font-black text-lg text-ink leading-tight">{card.label}</h3>
              </div>

              {/* Capabilities */}
              <div className="px-6 py-5">
                <ul className="space-y-3">
                  {card.items.map((item, j) => (
                    <li key={j} className="flex items-start gap-3">
                      <svg width="14" height="14" viewBox="0 0 14 14" fill="none" className="mt-1 flex-shrink-0">
                        <path d="M2.5 7.5 5 10l6.5-6.5" stroke={card.color} strokeWidth="1.75" strokeLinecap="round" strokeLinejoin="round" />
                      </svg>
                      <span className="text-sm text-ink-muted leading-snug">{item.text}</span>
                    </li>
                  ))}
                </ul>
              </div>
            </motion.div>
          ))}
        </div>

      </div>
    </section>
  );
}
