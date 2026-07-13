import type { Metadata } from "next";
import { Geist, Geist_Mono } from "next/font/google";
import "./globals.css";

const geistSans = Geist({
  variable: "--font-geist-sans",
  subsets: ["latin"],
});

const geistMono = Geist_Mono({
  variable: "--font-geist-mono",
  subsets: ["latin"],
});

export const metadata: Metadata = {
  title: "VarNova — Fast, Accurate, Intelligent Genomic Annotation",
  description:
    "VarNova is a Rust-native variant annotation engine with three-engine dispatch for SNV/Indel, Structural, and Mitochondrial variants. 993,000 variants/second.",
  keywords: ["genomics", "variant annotation", "bioinformatics", "ACMG", "HGVS", "VCF"],
};

export default function RootLayout({
  children,
}: Readonly<{ children: React.ReactNode }>) {
  return (
    <html
      lang="en"
      className={`${geistSans.variable} ${geistMono.variable} antialiased`}
    >
      <body className="bg-cream text-ink min-h-screen">{children}</body>
    </html>
  );
}
