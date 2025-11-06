result_dir = "results"

reference_genome_dir = "reference_genome"

Channel.value(file("Simkania.fasta")).set { Mauve_ref_genome }

Channel.value(file("GCF_002204515.fna")).set { reference_genome }


Channel.fromPath("$params.input_csv")
    .splitCsv(header:true)
    .map { row-> tuple(row.name, file("sra/${row.name}.sra")) }
    .set { to_parse_input }


process parse_input {
    input:
        tuple val(name), file(sra_file) from to_parse_input

    output:
        tuple (val(name), file(R1), file(R2)) into raw_reads
    
    script:
    R1="${name}_1.fastq"
    R2="${name}_2.fastq"
    """
        fastq-dump --split-3 $sra_file
    """
}


raw_reads.into { raw_reads_1; raw_reads_2 }

process fastqc {
    container "registry.hub.docker.com/staphb/fastqc:latest"
    publishDir "results/QC/"
    
    input:
        tuple val(name), file(R1), file(R2) from raw_reads_1

    output:
        file "*.html"

    script:
    """
    fastqc *.fastq
    """
}

process trimmomatic_trimming {
    String path = "/home/bmarquis/miniconda3/share/trimmomatic/adapters/"
    String adapter = "NexteraPE-PE.fa"

    publishDir "${result_dir}/trimmed"
    cpus 4

    input:
        tuple val(name), file(R1), file(R2) from raw_reads_2
    
    output:
        tuple (val(name), file("${name}_R1.fastq"), file("${name}_R2.fastq")) into to_filter

    script:
    R1_o1 = R1.name.replace(".fastq.gz", "_paired.fastq.gz")
    R1_o2 = R1.name.replace(".fastq.gz", "_unpaired.fastq.gz")
    R2_o1 = R2.name.replace(".fastq.gz", "_paired.fastq.gz")
    R2_o2 = R2.name.replace(".fastq.gz", "_unpaired.fastq.gz")
    """
        fastp -i $R1 -I $R2 -O ${name}_R2.fastq -o ${name}_R1.fastq

        # seqtk trimfq -q 0.01 $R1 > ${name}_R1.fastq
        # seqtk trimfq -q 0.01 $R2 > ${name}_R2.fastq
    """
}

/*
process filter_out_from_known_genomes {
    // TODO: should rename, put in "results" and every samples should be isolated in its own
    // directory
    publishDir "reference_genomes"
    cpus 20

    input:
        // maybe implement this as a list at some point
        file reference_genome
        tuple val(name), file(R1), file(R2) from to_filter

    output:
        file "unmapped_reads.lst" into unmapped_contigs
        tuple (val(name_wo_reference), file(R1_unmapped), file(R2_unmapped)) into to_spades
        tuple (val(name_wo_reference), file(R1_unmapped), file(R1)) into to_stats

    script:
    R1_unmapped = R1.name.replace(".fastq", "_wo_reference.fastq")
    R2_unmapped = R2.name.replace(".fastq", "_wo_reference.fastq")
    name_wo_reference = name + "_wo_reference"
    """
        bwa index ${reference_genome}
        bwa mem -t ${task.cpus} ${reference_genome} ${R1} ${R2} > alignment.sam
        samtools view -f 4 alignment.sam | cut -f 1 | sort | uniq > unmapped_reads.lst
        seqtk subseq ${R1} unmapped_reads.lst > ${R1_unmapped}
        seqtk subseq ${R2} unmapped_reads.lst > ${R2_unmapped}
    """
}


process Reads_stats {
    publishDir "reference_genomes"

    input:
        tuple val(name), file(R1), file(R1_unmapped) from to_stats

    output:
        file output

    script:
    output="${name}_reads.txt"
    """
    trimmed=`echo \"\$(cat $R1 | wc -l )/4\"|bc`
    cleaned=`echo \"\$(cat $R1_unmapped | wc -l )/4\"|bc`
    echo \"\$trimmed\t\$cleaned\" > $output
    """
} */



process assembly_spades {
    publishDir "${result_dir}/assembly"
    cpus 20

    input:
        tuple val(name), file(R1), file(R2) from to_filter

    output:
        tuple (val(name), file(R1), file(R2), file(scaffold_name)) into assembly_output
        tuple (val(name), file(gfa)) into assembly_graph
 
    script:
    scaffold_name = "${name}/scaffolds.fasta"
    gfa = "${name}/assembly_graph_with_scaffolds.gfa"
    kmers="21,33,55,77,91,127"
    flags=params.use_assembly_graph?"--careful":"--meta"
    """
        spades.py --meta -k $kmers -1 $R1 -2 $R2 -o ${name} --threads ${task.cpus}
    """
}


assembly_output.into { scaffold_to_mapping; to_assembly_quality; cat_bat }


process get_mapping {
    publishDir "mapping/${name}"
    cpus 8

    input:
        tuple val(name), file(R1), file(R2), file(scaffold) from scaffold_to_mapping

    output:
        tuple (val(name), file(output_file), file(scaffold)) into coverage
        tuple (val(name), file(R1), file(R2)) into to_final_QC
        // file qualimap_output

    script:
    output_file = name + "_coverage"
    qualimap_output = "alignment_sorted_stats/${name}.pdf"
    """
        bwa index ${scaffold}
        bwa mem -t 8 ${scaffold} ${R1} ${R2} | samtools sort -@8 -o alignment_sorted.bam -
        samtools depth -aa alignment_sorted.bam > ${output_file}
        samtools index alignment_sorted.bam
        # qualimap bamqc -bam alignment_sorted.bam -outfile ${name}.pdf
    """
}


coverage.into { to_gen_cov_size_plot; to_gen_coverage_from_taxonomy_1 }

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

process gen_cov_size_plot {
    publishDir "assembly_quality"

    input:
        tuple val(name), file(coverage), file(fasta) from to_gen_cov_size_plot

    output:
        tuple(val(name), file(output_file_name)) into contigs_summary

    script:
    output_file_name = name + "_value_list"
    """
        #!/usr/bin/env python
        
        # gen GC vs coverage plot
        import scripts
        tuple_list = scripts.compute_cov_to_length("${coverage}", "${fasta}", "${output_file_name}")
    """
}


process taxonomy_cat_bat {
    container "quay.io/biocontainers/cat:5.2.3--hdfd78af_1"
    cpus 20

    publishDir "${result_dir}/taxonomy/${name}"

    input:
        tuple val(name), file(R1), file(R2), file(scaffold) from cat_bat

    output:
        // tuple(val(name), file("cat_bat_${name}")) into to_cat_bat_post_process
        tuple(val(name), file("out.CAT.contig2classification.txt")) into to_cat_bat_post_process

    script:
    """
        CAT contigs --no_stars -c ${scaffold} -n ${task.cpus} -d /data/databases/cat_bat/db -t /data/databases/cat_bat/tax/
        #CAT add_names -i out.CAT.contig2classification.txt -o cat_bat_${name} -t /data/databases/cat_bat/tax/
    """
}


// TODO: merge with taxonomy_cat_bat
process process_cat_bat_output {
    publishDir "${result_dir}/tsv/${name}"

    input:
        tuple val(name), file(cat_bat_output) from to_cat_bat_post_process

    output:
        tuple (val(name), file(tsv_file)) into cat_bat_taxo_names

    script:
    tsv_file = "${name}_binning.tsv"
    """
    #!/usr/bin/env python
    # baz

    import scripts
    scripts.extract_lineage("$cat_bat_output", "$tsv_file")
    """
}


cat_bat_taxo_names.join(contigs_summary).set { to_merge }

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

merged_infos.into { to_bandage; to_filtering; to_plot_with_taxonomy; to_gen_coverage_from_taxonomy_2 }


to_gen_coverage_from_taxonomy_1.join(to_gen_coverage_from_taxonomy_2).set { to_gen_coverage_from_taxo }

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
assembly_graph.into { assembly_graph_1; assembly_graph_2 }

assembly_graph_2.map {
    tuple("${it[0]}_filtered", file(it[1]))
}.set { assembly_graph_2_mapped_name}

assembly_graph_1.join(to_bandage).set { to_bandage_csv_1 }
assembly_graph_2_mapped_name.join(to_bandage_csv_filtered).set { to_bandage_csv_2 }


to_bandage_csv_1.mix(to_bandage_csv_2).set { to_bandage_csv }

if (params.use_assembly_graph) {
    suffix = "_from_assembly_graph"
} else {
    suffix = "_wo_reference"
}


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
