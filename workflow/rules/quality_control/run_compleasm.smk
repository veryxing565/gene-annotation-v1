rule run_compleasm:
    """
    Run compleasm to generate BUSCO-based hints for AUGUSTUS.

    Uses scripts/compleasm_to_hints.py which:
    1. Runs compleasm on the genome to identify BUSCO genes
    2. Filters for complete single/duplicated BUSCOs without frameshifts
    3. Converts miniprot alignments to CDSpart hints for AUGUSTUS
    4. Reports BUSCO completeness scores

    The --library_path flag points to the shared pre-downloaded lineage
    directory so compleasm doesn't re-download for every scenario.

    Input:
        genome: Genome assembly FASTA file

    Output:
        compleasm_hints: BUSCO-based CDSpart hints in GFF format
        compleasm_log: Log file
        compleasm_summary: BUSCO completeness summary
    """
    input:
        genome=lambda w: os.path.join(get_braker_dir(w), "genome.fa")
    output:
        compleasm_hints="output/{sample}/compleasm_hints.gff",
        compleasm_log="output/{sample}/compleasm_to_hints.log",
        compleasm_summary="output/{sample}/compleasm_genome_out/summary.txt"
    log:
        "logs/{sample}/compleasm/compleasm.log"
    benchmark:
        "benchmarks/{sample}/run_compleasm/run_compleasm.txt"
    params:
        busco_lineage=lambda w: get_busco_lineage(w),
        compleasm_outdir=lambda w: f"output/{w.sample}/compleasm_genome_out",
        library_path=config['compleasm_download_path'],
        executable=config_parser.get('paths', 'compleasm_executable', fallback='compleasm'),
        script=os.path.join(script_dir, "compleasm_to_hints.py")
    threads: int(config['slurm_args']['cpus_per_task'])
    resources:
        mem_mb=int(config['slurm_args']['mem_of_node']),
        runtime=int(config['slurm_args']['max_runtime'])
    # Host executable and local library are identical to the panel evaluator.
    shell:
        r"""
        set -euo pipefail
        export PYTHONNOUSERSITE=1
        test -d {params.library_path:q}/{params.busco_lineage:q}
        test -f {params.library_path:q}/{params.busco_lineage:q}.done
        echo "[INFO] Host Compleasm: {params.executable}" > {log}
        echo "[INFO] Local library: {params.library_path}" >> {log}
        python3 {params.script:q} -p {params.executable:q} -g {input.genome:q} \
            -d {params.busco_lineage:q} -t {threads} -o {output.compleasm_hints:q} \
            -s {params.compleasm_outdir:q} -L {params.library_path:q} \
            > {output.compleasm_log:q} 2>&1
        test -s {output.compleasm_summary:q}
        grep -Fq "lineage: {params.busco_lineage}" {output.compleasm_summary:q}
        grep -Eq '^N:[[:space:]]*[1-9][0-9]*' {output.compleasm_summary:q}
        grep -qw CDSpart {output.compleasm_hints:q} || {{
            echo "[ERROR] No CDSpart hints. Check {output.compleasm_log}" >> {log}
            exit 1
        }}
        wc -l {output.compleasm_hints:q} >> {log}
        VERSIONS_FILE=output/{wildcards.sample}/software_versions.tsv
        COMPLEASM_VER=$({params.executable:q} --version 2>&1)
        ( flock 9
          printf "compleasm\t%s\n" "$COMPLEASM_VER" >> "$VERSIONS_FILE"
        ) 9>"$VERSIONS_FILE.lock"
        # Report
        REPORT_DIR=output/{wildcards.sample}
        source {script_dir}/report_citations.sh
        cite compleasm "$REPORT_DIR"
        cite miniprot "$REPORT_DIR"

        # Remove compleasm genome internal files (miniprot alignments, working dirs).
        # Keep only summary.txt which is the Snakemake-tracked output.
        find {params.compleasm_outdir} -mindepth 1 -type f ! -name 'summary.txt' \
            -delete 2>/dev/null || true
        find {params.compleasm_outdir} -mindepth 1 -type d -empty \
            -delete 2>/dev/null || true
        """

