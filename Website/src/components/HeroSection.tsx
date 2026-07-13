"use client";

import { motion } from "motion/react";
import { HoleBackground } from "@/components/animate-ui/components/backgrounds/hole";
import { useEffect, useState } from "react";

const VARIANT_TYPES = [
  { label: "Small Variants",        accent: "#0891B2" },
  { label: "Structural Variants",   accent: "#7C3AED" },
  { label: "Mitochondrial Variants", accent: "#0891B2" },
];

function RotatingVariantType() {
  const [index, setIndex] = useState(0);
  const [exiting, setExiting] = useState(false);

  useEffect(() => {
    const id = setInterval(() => {
      setExiting(true);
      const swap = setTimeout(() => {
        setIndex((i) => (i + 1) % VARIANT_TYPES.length);
        setExiting(false);
      }, 320);
      return () => clearTimeout(swap);
    }, 2800);
    return () => clearInterval(id);
  }, []);

  return (
    <motion.span
      animate={{
        opacity: exiting ? 0 : 1,
        y: exiting ? -14 : 0,
        filter: exiting ? "blur(4px)" : "blur(0px)",
      }}
      transition={{ duration: 0.3, ease: "easeInOut" }}
      style={{ color: VARIANT_TYPES[index].accent, display: "inline-block" }}
      className="font-black italic"
    >
      {VARIANT_TYPES[index].label}
    </motion.span>
  );
}

export default function HeroSection() {
  return (
    <section className="relative h-screen min-h-[640px] bg-white overflow-hidden">

      {/* HoleBackground — fills the section */}
      <div className="absolute inset-0 pointer-events-none">
        <HoleBackground
          strokeColor="#07080a"
          numberOfLines={55}
          numberOfDiscs={55}
          particleRGBColor={[139, 92, 246]}
          className="size-full"
        />
      </div>

      {/* Content */}
      <div className="relative z-10 flex flex-col items-center justify-center h-full text-center px-6 pt-16">

        {/* Headline */}
        <div className="mb-8">
          <motion.div
            initial={{ opacity: 0, y: 30, filter: "blur(8px)" }}
            animate={{ opacity: 1, y: 0, filter: "blur(0px)" }}
            transition={{ delay: 0.4, duration: 0.65, ease: [0.22, 1, 0.36, 1] }}
            className="font-black text-ink text-[clamp(2.6rem,7.5vw,6.2rem)] tracking-tighter leading-[0.9]"
          >
            One Framework.
          </motion.div>

          <motion.div
            initial={{ opacity: 0, y: 30, filter: "blur(8px)" }}
            animate={{ opacity: 1, y: 0, filter: "blur(0px)" }}
            transition={{ delay: 0.58, duration: 0.65, ease: [0.22, 1, 0.36, 1] }}
            className="font-black text-[clamp(2.6rem,7.5vw,6.2rem)] tracking-tighter leading-[0.9] my-1"
            style={{ minHeight: "1.1em" }}
          >
            <RotatingVariantType />
          </motion.div>

          <motion.div
            initial={{ opacity: 0, y: 30, filter: "blur(8px)" }}
            animate={{ opacity: 1, y: 0, filter: "blur(0px)" }}
            transition={{ delay: 0.75, duration: 0.65, ease: [0.22, 1, 0.36, 1] }}
            className="font-black text-ink text-[clamp(2.6rem,7.5vw,6.2rem)] tracking-tighter leading-[0.9]"
          >
            Clinical Ready.
          </motion.div>
        </div>

        {/* Subtitle */}
        <motion.p
          initial={{ opacity: 0, y: 18 }}
          animate={{ opacity: 1, y: 0 }}
          transition={{ delay: 0.95, duration: 0.6 }}
          className="max-w-xl text-[1rem] leading-[1.7] mb-10"
          style={{ color: "rgba(14,14,18,0.55)" }}
        >
          A unified genomic variant interpretation framework that automatically
          classifies, annotates, and clinically interprets{" "}
          <span className="text-ink font-medium">small variants</span>,{" "}
          <span className="text-ink font-medium">structural variants</span>, and{" "}
          <span className="text-ink font-medium">mitochondrial variants</span>{" "}
          in a single workflow.
        </motion.p>

        {/* CTA */}
        <motion.div
          initial={{ opacity: 0, y: 16 }}
          animate={{ opacity: 1, y: 0 }}
          transition={{ delay: 1.15, duration: 0.5 }}
          className="flex flex-wrap gap-4 justify-center"
        >
          <motion.a
            href="#install"
            className="px-7 py-3 bg-teal text-white font-bold text-sm rounded-full tracking-wide shadow-lg shadow-teal/25"
            whileHover={{ scale: 1.05 }}
            whileTap={{ scale: 0.97 }}
          >
            Get Started
          </motion.a>
          <motion.a
            href="#workflow"
            className="px-7 py-3 border border-ink/20 text-ink/70 font-medium text-sm rounded-full tracking-wide backdrop-blur-sm transition-colors hover:border-ink/40 hover:text-ink"
            whileHover={{ scale: 1.03 }}
            whileTap={{ scale: 0.97 }}
          >
            See How It Works →
          </motion.a>
        </motion.div>

        {/* Scroll hint */}
        <motion.div
          initial={{ opacity: 0 }}
          animate={{ opacity: 1 }}
          transition={{ delay: 1.8, duration: 0.8 }}
          className="mt-8 flex flex-col items-center gap-1.5"
        >
          <span className="text-[10px] font-semibold tracking-widest uppercase text-ink/25">
            Scroll
          </span>
          <motion.div
            className="w-px h-7 bg-gradient-to-b from-ink/20 to-transparent"
            animate={{ scaleY: [1, 0.4, 1], opacity: [0.5, 1, 0.5] }}
            transition={{ duration: 1.8, repeat: Infinity, ease: "easeInOut" }}
          />
        </motion.div>
      </div>
    </section>
  );
}
