process sra_to_fastq {
    conda "conda/sra-tools.yaml"

    input:
        tuple val(name), path(sra_file)

    output:
        tuple (val(name), path(R1), path(R2))
    
    script:
    R1="${sra_file.name}_1.fastq"
    R2="${sra_file.name}_2.fastq"
    """
        fasterq-dump --split-3 $sra_file
    """
}


process fastp_trimming {
    conda "conda/fastp.yaml"
    cpus 3

    input:
        tuple val(name), file(R1), file(R2)

    output:
        tuple (val(name), file(R1_trimmed), file(R2_trimmed))

    script:
    R1_trimmed="${name}_R1_trimmed.fastq.gz"
    R2_trimmed="${name}_R2_trimmed.fastq.gz"
    """
        fastp -i ${R1} -I ${R2} \
            -o ${R1_trimmed} -O ${R2_trimmed}
    """
}


process assembly_spades {
    container "staphb/spades:4.2.0"
    publishDir "assembly/${name}"
    cpus 40

    input:
        tuple val(name), file(R1), file(R2)

    output:
        tuple (val(name), file(contigs_file), file(assembly_graph))

    script:
    contigs_file="${name}/scaffolds.fasta"
    assembly_graph="${name}/assembly_graph_with_scaffolds.gfa"
    """
        spades.py --meta -1 $R1 -2 $R2 -o ${name} --threads ${40}
    """
}


process bwa_map {
    conda "conda/samtools.yaml"
    cpus 8

    input:
        tuple val(name), file(R1), file(R2), file(scaffold), file(gfa)

    output:
        tuple (val(name), file(output_file), file(scaffold)) into coverage

    script:
    output_file = name + "_coverage"
    """
        bwa index ${scaffold}
        bwa mem -t 8 ${scaffold} ${R1} ${R2} | samtools sort -@8 -o alignment_sorted.bam -
        samtools depth -aa alignment_sorted.bam > ${output_file}
    """
}



process qualimap {
    conda "conda/qualimap.yaml"
    publishDir "qualimap/${name}"
    
    input:
        tuple val(name), file(alignment), file(index)

    output:
        

    script:
    """
        qualimap bamqc -bam alignment_sorted.bam -outfile ${name}
    """
}


process assembly_quality {
    publishDir "assembly_quality"

    container "registry.hub.docker.com/staphb/quast:latest"

    input:
        tuple val(name), file(R1), file(R2), file(scaffolds) from to_assembly_quality
        
    output:
        file "${name}_assembly_metrics/*"
    
    script:
    """
        quast.py -o ${name}_assembly_metrics ${scaffolds}
    """
}


process filter_small_contigs {
    conda "conda/biopython.yaml"

    input:
        tuple val(name), file(fasta), file(gfa)

    output:
        tuple (val(name), file(filtered_fasta), file(gfa))

    script:
    filtered_fasta="${name}_filtered.fasta"
    """
    #!/usr/bin/env python

    import scripts
    scripts.filter_small("${fasta}", "${filtered_fasta}", $params.min_size)
    """
}


process taxonomy_cat_bat {
    // container "quay.io/biocontainers/cat:6.0.1--hdfd78af_1"
    conda "conda/cat_bat.yaml"
    cpus 20

    publishDir "taxonomy/${name}"

    input:
        tuple val(name), file(scaffold), file(gfa)

    output:
        tuple(val(name), file("out.CAT.contig2classification.txt"), file(scaffold), file(gfa))

    script:
    """
        CAT_pack contigs --no_stars -c ${scaffold} -n ${task.cpus} --index_chunks 1 \
            -d ${params.db_folder}/cat_bat_2023/20231120_CAT_gtdb/db \
            -t ${params.db_folder}/cat_bat_2023/20231120_CAT_gtdb/tax
        #CAT add_names -i out.CAT.contig2classification.txt -o cat_bat_${name} -t /data/databases/cat_bat/tax/
    """
}


// TODO: merge with taxonomy_cat_bat
process process_cat_bat_output {
    conda "conda/biopython.yaml"
    publishDir "results/${name}/gfa"

    input:
        tuple val(name), file(cat_bat_output), file(fasta), file(gfa)

    output:
        tuple (val(name), file(fasta_simplified), file(gfa_simplified))

    script:
    fasta_simplified="${name}_contigs.fasta"
    gfa_simplified="${gfa}_simplified.gfa"
    """
    #!/usr/bin/env python

    import scripts
    scripts.extract_lineage("$cat_bat_output", "$tsv_file" )
    scripts.extract_subgroups("$name", "$tsv_file", "$gfa", "$fasta")
    
    # split scaffolds into contigs + concatenate all fragments into a single fasta with
    # a suffix to identify to which fragment contigs belong
    scripts.post_process("${name}")
    """
}


process merge_contigs_infos {
    publishDir "${result_dir}/merged_contig_infos/${name}"

    input:
        tuple val(name), file(tsv_file), file(contigs_summary) from to_merge

    output:
        tuple (val(name), file(name_merge_infos)) into merged_infos

    script:
    name_merge_infos = "${name}_merged_infos"
    """
    #!/usr/bin/env python
    # how do you even work?
    
    import scripts
    scripts.merge_contigs_infos("${contigs_summary}", "${tsv_file}", "${name_merge_infos}")
    """
}


process filter_contigs_stats {
    publishDir "${result_dir}/statistics/${name}"

    input:
        tuple val(name), file(cov_file), file(scaffold), file(merged_infos) from to_gen_coverage_from_taxo

    output:
        tuple (val(output_name), file(output_merged_info)) into to_bandage_csv_filtered
        tuple (val(name), file(output_fasta)) into to_finalize_genomes
        file "*.png" into plots
        file statistics_file into stats
        tuple (val(name), file(high_coverage_fasta), file(high_gc_fasta)) into high_coverage_fasta
        tuple (val(name), file(filtered_out)) into filtered_out

    script:
    output_fasta = "${name}_scaffold_filtered.fasta"
    output_merged_info = "${name}_merged_filtered_infos"
    output_name = "${name}_filtered"
    output_plot = "${name}_plot.png"
    high_coverage_fasta = "${name}_high_coverage.fasta"
    high_gc_fasta = "${name}_high_gc.fasta"
    statistics_file = "${name}_statistics.txt"
    gen_from_tree=(params.use_assembly_graph)? "True": "False"
    filtered_out="${name}_filtered_out.fasta"
    """
    #!/usr/bin/env python
    # foobar

    import scripts
    scripts.gen_coverage_from_taxonomy("${cov_file}", "${scaffold}", "${merged_infos}", "${name}", $gen_from_tree)
    """
}


// separated in two to generate two CSVs for bandage node coloration:
// - one with all the contigs from the assembler
// - one with only the contigs that passed the filter
process finalize_draft_genomes {
    publishDir "$params.draft_genomes_dir"
    container "registry.hub.docker.com/staphb/quast:latest"

    input:
        tuple val(name), file(fasta) from to_finalize_genomes

    output:
        tuple(val(name), file(finalized_genome)) into to_prokka
        file output_csv
        file quast_report_txt

    script:
    shortened_name=name.replace(suffix, "") // remove the suffix
    finalized_genome="${shortened_name}_draft.fasta"
    output_csv="${shortened_name}.csv"
    publish_dir="${baseDir}/draft_genomes"
    quast_report_txt="${shortened_name}_quast.txt"
    """
    cp ${fasta} ${finalized_genome}
    echo "${shortened_name},${publish_dir}/${finalized_genome}" > ${output_csv}
    quast.py -o report ${fasta}
    cp report/report.txt ${quast_report_txt}
    """
}


process collect_statistics {
    publishDir "Statistics"
    input:
        file stat_files from stats.collect()
        
    output:
        file all_stats

    script:
    all_stats="statistics.txt"
    """
    for i in "${stat_files}"
    do
       tail -n 1 \$i >> ${all_stats} 
    done
    """
}


process gen_bandage_csv_file {
    publishDir "${result_dir}/bandage/"

    input:
        tuple val(name), file(graph), file(info_file) from to_bandage_csv

    output:
        file csv_file

    script:
    csv_file = "${name}_bandage_colour.csv"
    """
    #!/usr/bin/env python

    import scripts
    contig_to_nodes = scripts.parse_gfa_file("${graph}")
    scripts.gen_bandage_csv_file(contig_to_nodes, "${info_file}", "${csv_file}")
    """
}


process finalize {
    conda "conda/biopython.yaml"
    publishDir "assemblies/${name}"

    input:

    output:
        tuple (file(gfa), file(assembly), file(summary))

    script:
    """
    #!/usr/bin/env python
    """
}


workflow {
    sra_files = channel.fromPath("sra_list.lst").splitCsv()
            .map { it -> tuple(it[0], file("sras/${it[0]}/${it[0]}.sra")) }

    sra_to_fastq(sra_files)
    fastp_trimming(sra_to_fastq.out)
    assembly_spades(fastp_trimming.out)

    filter_small_contigs(assembly_spades.out)
    taxonomy_cat_bat(filter_small_contigs.out)
    process_cat_bat_output(taxonomy_cat_bat.out)

    joined = fastp_trimming.out.join(process_cat_bat_output.out)
    bwa_map(joined)
    finalize(bwa_map.out)
}

