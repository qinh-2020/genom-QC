import glob
import os


samples, = glob_wildcards("{sample}.GRCh38.dragen-germline.cram")

rule all:
  input:
    expand("snpahoy/{sample}.snpahoy.completed", sample=samples)


rule snpahoy:
  input:
    bam = "{sample}.GRCh38.dragen-germline.cram",
  output:
    json = "snpahoy/{sample}_snpahoy.json"
  log:
    "snpahoy/{sample}.snpahoy.log"
  shell:
    """
      snpahoy germline \
        --bed_file /drift/users/qin/AKP/akp_scripts/tumor_DNA_pipeline/id_snps_msk.bed \
        --reference_fasta_file /drift/users/qin/reference/hg38.fa \
        --bam_file {input.bam} \
        --output_json_file {output.json} > {log} 2>&1
    """


rule touch_completed:
  output:
    "snpahoy/{sample}.snpahoy.completed"
  input:
    rules.snpahoy.output
  shell:
    "touch {output}"