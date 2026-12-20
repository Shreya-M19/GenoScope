import os
import tempfile
import unittest

from genoscope import (
    align_paired_reads_live,
    annotate_codon_effect,
    build_html_report,
    build_kmer_index,
    build_vcf_content,
    call_variants_from_pileup_live,
    parse_fastq_metrics,
    parse_reference_fasta,
    revcomp,
    sanitize_identifier,
    trim_paired_fastq_files,
    try_align_orientation,
)
from genoscope.cli import run_cli_pipeline

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAMPLE_DIR = os.path.join(REPO_ROOT, "sample_data")


class TestGenoScopeEngine(unittest.TestCase):
    def test_revcomp_and_identifier_sanitization(self):
        self.assertEqual(revcomp("ATGCatgc"), "gcatGCAT")
        self.assertEqual(sanitize_identifier("../../etc/passwd<script>"), "passwd_script")
        self.assertEqual(sanitize_identifier("   "), "Sample_01")

    def test_codon_consequence_rules(self):
        # ATG GAA AAA -> Met Glu Lys
        cds = "ATGGAAAAA"
        eff_syn, imp_syn, _ = annotate_codon_effect(cds, 5, "A", "G", "SNP")  # GAA -> GAG (Glu=Glu)
        self.assertIn("synonymous_variant", eff_syn)
        self.assertEqual(imp_syn, "LOW")

        eff_stop, imp_stop, _ = annotate_codon_effect(cds, 3, "G", "T", "SNP")  # GAA -> TAA (Glu->*)
        self.assertIn("stop_gained", eff_stop)
        self.assertEqual(imp_stop, "HIGH")

        eff_fs, imp_fs, _ = annotate_codon_effect(cds, 3, "G", "GA", "INSERTION")
        self.assertIn("frameshift_variant", eff_fs)
        self.assertEqual(imp_fs, "HIGH")

    def test_seed_and_extend_snp_and_indels(self):
        ref_seq = "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAACTACTTCCTGAAAACAAC"
        contigs = [{"id": "c1", "chrom": "17", "chrom_ucsc": "chr17", "start": 100, "gene": "TP53", "seq": ref_seq}]
        idx = build_kmer_index(contigs, k=11)

        # 1 SNP at pos 35 (C->A)
        snp_read = ref_seq[:35] + "A" + ref_seq[36:75]
        aln_snp = try_align_orientation(snp_read, "I" * len(snp_read), contigs, idx, k=11)
        self.assertIsNotNone(aln_snp)
        self.assertEqual(aln_snp["cigar"], f"{len(snp_read)}M")
        self.assertEqual(aln_snp["mismatches"], 1)

        # 2bp insertion
        ins_read = ref_seq[:35] + "TT" + ref_seq[35:73]
        aln_ins = try_align_orientation(ins_read, "I" * len(ins_read), contigs, idx, k=11)
        self.assertIsNotNone(aln_ins)
        self.assertIn("2I", aln_ins["cigar"])

        # 2bp deletion
        del_read = ref_seq[:35] + ref_seq[37:77]
        aln_del = try_align_orientation(del_read, "I" * len(del_read), contigs, idx, k=11)
        self.assertIsNotNone(aln_del)
        self.assertIn("2D", aln_del["cigar"])

    def test_synchronized_paired_trimming_and_bundled_panel_pipeline(self):
        r1 = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R1.fastq")
        r2 = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R2.fastq")
        ref = os.path.join(SAMPLE_DIR, "hg38_cancer_panel_ref.fasta")

        m1 = parse_fastq_metrics(r1)
        self.assertEqual(m1["total_reads"], 360)
        self.assertGreater(m1["q30_percent"], 80.0)

        with tempfile.TemporaryDirectory() as tmp:
            summary = run_cli_pipeline(r1, r2, ref, tmp, sample_name="PanelTest")
            self.assertGreaterEqual(summary["alignment"]["mapping_rate"], 94.0)
            self.assertEqual(summary["called_variants"], 6)
            self.assertTrue(os.path.exists(summary["artifacts"]["vcf"]))
            self.assertTrue(os.path.exists(summary["artifacts"]["sam"]))

            with open(summary["artifacts"]["vcf"], "r", encoding="utf-8") as vf:
                vcf_txt = vf.read()
            self.assertIn("##fileformat=VCFv4.2", vcf_txt)
            self.assertIn("KRAS", vcf_txt)
            self.assertIn("BRCA1", vcf_txt)

    def test_html_report_xss_escaping(self):
        contigs = parse_reference_fasta(os.path.join(SAMPLE_DIR, "hg38_cancer_panel_ref.fasta"))
        self.assertEqual(len(contigs), 6)
        html_out = build_html_report("<script>alert(1)</script>", {"total_reads": 10}, None)
        self.assertNotIn("<script>alert(1)</script>", html_out)
        self.assertIn("&lt;script&gt;alert(1)&lt;/script&gt;", html_out)


if __name__ == "__main__":
    unittest.main()
