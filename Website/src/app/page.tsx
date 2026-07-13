import Navbar from "@/components/Navbar";
import HeroSection from "@/components/HeroSection";
import StatsBar from "@/components/StatsBar";
import WorkflowSection from "@/components/WorkflowSection";
import BenchmarkSection from "@/components/BenchmarkSection";
import FeaturesSection from "@/components/FeaturesSection";
import PerformanceSection from "@/components/PerformanceSection";
import InstallSection from "@/components/InstallSection";
import Footer from "@/components/Footer";

export default function Home() {
  return (
    <>
      <Navbar />
      <main>
        <HeroSection />
        <StatsBar />
        <WorkflowSection />
        <BenchmarkSection />
        <FeaturesSection />
        <PerformanceSection />
        <InstallSection />
      </main>
      <Footer />
    </>
  );
}
