# =====================================================================
#  Módulo 3 · prepare_reference — FASTA, GFF3 e índices (BWA, SAMtools)
# =====================================================================


rule prepare_reference:
    input:
        fasta=config["reference"]["fasta_gz"],
        gff=config["reference"]["gff_gz"],
    output:
        fasta=REF,
        gff="results/reference/annotation.gff3",
        chrom_map="results/reference/chrom_map.tsv",
        check="results/reference/reference_check.tsv",
    log: "logs/reference/prepare_reference.log"
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/prepare_reference.py --fasta {input.fasta} --gff {input.gff} "
        "--fasta-out {output.fasta} --gff-out {output.gff} --map-out {output.chrom_map} "
        "--check-out {output.check} 2> {log}"


rule index_reference:
    input: REF
    output:
        fai=REF + ".fai",
        bwa=multiext(REF, ".amb", ".ann", ".bwt", ".pac", ".sa"),
    log: "logs/reference/index_reference.log"
    conda: "../../environments/align.yaml"
    shell:
        """
        samtools faidx {input} 2> {log}
        bwa index {input} 2>> {log}
        n=$(cut -f1 {output.fai} | grep -cxE 'I|II|III|IV|V|VI|VII|VIII|IX|X|XI|XII|XIII|XIV|XV|XVI')
        if [ "$n" -ne 16 ]; then echo "ERROR: se esperaban 16 cromosomas nucleares, hay $n" >> {log}; exit 1; fi
        """
