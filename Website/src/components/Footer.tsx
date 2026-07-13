import Image from "next/image";

export default function Footer() {
  return (
    <footer className="bg-surface border-t border-ink/8 py-12 px-6">
      <div className="max-w-6xl mx-auto flex flex-col md:flex-row items-center justify-between gap-6">
        <div className="flex flex-col items-center md:items-start gap-2">
          <Image
            src="/logo.png"
            alt="VarNova"
            width={130}
            height={40}
            className="h-8 w-auto object-contain"
          />
          <p className="text-xs text-ink-muted">
            Fast · Accurate · Intelligent Genomic Annotation
          </p>
        </div>

        <div className="flex gap-8 text-sm text-ink-muted">
          <a href="#workflow" className="hover:text-navy transition-colors">How It Works</a>
          <a href="#features" className="hover:text-navy transition-colors">Features</a>
          <a href="#performance" className="hover:text-navy transition-colors">Performance</a>
          <a href="#install" className="hover:text-navy transition-colors">Install</a>
        </div>

        <p className="text-xs text-ink-muted">
          © {new Date().getFullYear()} VarNova. Open source.
        </p>
      </div>
    </footer>
  );
}
