import glob
import os

from pathlib import Path

SCRIPT_DIR = Path(workflow.basedir)

samples, = glob_wildcards("{sample}.GRCh38.dragen.mapping_metrics.csv")

rule all:
  input:
    expand("{sample}.dna_qc.completed", sample=samples)



rule germline_qc:
    input:
        mapping="{sample}.GRCh38.dragen.mapping_metrics.csv",
        gc="{sample}.GRCh38.dragen.gc_metrics.csv",
        coverage="{sample}.GRCh38.dragen.wgs_coverage_metrics.csv",
        cnv="{sample}.GRCh38.dragen.cnv_metrics.csv",
        sv="{sample}.GRCh38.dragen.sv_metrics.csv",
        vc="{sample}.GRCh38.dragen.vc_metrics.csv",
        cnv_vcf="{sample}.GRCh38.dragen.cnv.vcf.gz",
        cnv_sv_vcf="{sample}.GRCh38.dragen.cnv_sv.vcf.gz",
    output:
        "{sample}_combined_germline_qc.tsv"
    shell:
        """
        python "{SCRIPT_DIR}/summary_dragen_germline_qc.py" \
          --mapping {input.mapping} \
          --gc {input.gc} \
          --coverage {input.coverage} \
          --cnv {input.cnv} \
          --sv {input.sv} \
          --vc {input.vc} \
          --cnv-vcf {input.cnv_vcf} \
          --cnv-sv-vcf {input.cnv_sv_vcf} \
          -o {output}
        """



rule touch_completed:
  output:
    "{sample}.dna_qc.completed"
  input:
    rules.germline_qc.output
  shell:
    "touch {output}"
