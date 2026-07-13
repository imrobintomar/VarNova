"use client";

import Image from "next/image";
import { useEffect, useRef, useState, useCallback } from "react";
import { motion, useSpring } from "motion/react";

const NAV_LINKS = [
  { href: "#workflow", label: "How It Works" },
  { href: "#features", label: "Features" },
  { href: "#performance", label: "Performance" },
  { href: "/docs", label: "Docs" },
  { href: "#install", label: "Install" },
];

function MagneticLetter({ char }: { char: string }) {
  const ref = useRef<HTMLSpanElement>(null);
  const x = useSpring(0, { stiffness: 400, damping: 25 });
  const y = useSpring(0, { stiffness: 400, damping: 25 });

  const handleMouseMove = useCallback(
    (e: MouseEvent) => {
      if (!ref.current) return;
      const rect = ref.current.getBoundingClientRect();
      const cx = rect.left + rect.width / 2;
      const cy = rect.top + rect.height / 2;
      const dist = Math.hypot(e.clientX - cx, e.clientY - cy);
      const maxDist = 55;
      if (dist < maxDist) {
        const force = (1 - dist / maxDist) ** 1.5 * 9;
        const angle = Math.atan2(e.clientY - cy, e.clientX - cx);
        x.set(-Math.cos(angle) * force);
        y.set(-Math.sin(angle) * force);
      } else {
        x.set(0);
        y.set(0);
      }
    },
    [x, y]
  );

  useEffect(() => {
    window.addEventListener("mousemove", handleMouseMove);
    return () => window.removeEventListener("mousemove", handleMouseMove);
  }, [handleMouseMove]);

  if (char === " ") {
    return <span style={{ display: "inline-block", width: "0.28em" }} />;
  }

  return (
    <motion.span
      ref={ref}
      style={{ x, y, display: "inline-block", lineHeight: 1 }}
    >
      {char}
    </motion.span>
  );
}

function MagneticLink({ href, label }: { href: string; label: string }) {
  const [hovered, setHovered] = useState(false);
  return (
    <a
      href={href}
      onMouseEnter={() => setHovered(true)}
      onMouseLeave={() => setHovered(false)}
      className="relative text-sm font-medium tracking-wide text-ink-muted hover:text-navy transition-colors duration-200 py-1 px-0.5"
      style={{ letterSpacing: "0.02em" }}
    >
      {label.split("").map((char, i) => (
        <MagneticLetter key={i} char={char} />
      ))}
      <motion.span
        className="absolute bottom-0 left-0 h-px bg-teal"
        initial={{ scaleX: 0, originX: 0 }}
        animate={{ scaleX: hovered ? 1 : 0 }}
        transition={{ duration: 0.25, ease: "easeOut" }}
        style={{ width: "100%" }}
      />
    </a>
  );
}

export default function Navbar() {
  const [scrolled, setScrolled] = useState(false);

  useEffect(() => {
    const onScroll = () => setScrolled(window.scrollY > 40);
    window.addEventListener("scroll", onScroll, { passive: true });
    return () => window.removeEventListener("scroll", onScroll);
  }, []);

  return (
    <motion.header
      className="fixed top-0 left-0 right-0 z-50 transition-all duration-300"
      style={{
        backgroundColor: scrolled ? "rgba(245,241,235,0.92)" : "transparent",
        backdropFilter: scrolled ? "blur(12px)" : "none",
        borderBottom: scrolled ? "1px solid rgba(14,14,18,0.08)" : "none",
      }}
      initial={{ y: -80 }}
      animate={{ y: 0 }}
      transition={{ duration: 0.6, ease: "easeOut" }}
    >
      <div className="max-w-7xl mx-auto px-6 h-16 flex items-center justify-between">
        {/* Logo */}
        <a href="#" className="flex-shrink-0">
          <Image
            src="/logo.png"
            alt="VarNova"
            width={160}
            height={80}
            className="h-20 w-auto object-contain"
            priority
          />
        </a>

        {/* Nav links */}
        <nav className="hidden md:flex items-center gap-8">
          {NAV_LINKS.map((link) => (
            <MagneticLink key={link.href} {...link} />
          ))}
          <motion.a
            href="#install"
            className="ml-2 px-5 py-2 bg-navy text-cream text-sm font-semibold rounded-full tracking-wide"
            whileHover={{ scale: 1.04, backgroundColor: "#1B2F6B" }}
            whileTap={{ scale: 0.97 }}
            style={{ letterSpacing: "0.02em" }}
          >
            Get Started
          </motion.a>
        </nav>

        {/* Mobile: hamburger placeholder */}
        <button className="md:hidden p-2 text-ink" aria-label="Menu">
          <svg width="22" height="16" viewBox="0 0 22 16" fill="none">
            <rect width="22" height="2" rx="1" fill="currentColor" />
            <rect y="7" width="16" height="2" rx="1" fill="currentColor" />
            <rect y="14" width="22" height="2" rx="1" fill="currentColor" />
          </svg>
        </button>
      </div>
    </motion.header>
  );
}
