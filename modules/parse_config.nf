process parse_config {

    input:
    path species_config
    path information_config

    output:
    path "config.txt", emit: info

    script:
    """
    python3 ${projectDir}/bin/parse_config.py \\
    --species_config ${species_config} \\
    --information_config ${information_config} \\
    --species ${params.reference.species} \\
    ${params.reference.build ? "--build ${params.reference.build}" : ""} \\
    ${params.reference.gtf ? "--gtf ${params.reference.gtf}" : ""} \\
    ${params.reference.fasta ? "--genome_fasta ${params.reference.fasta}" : ""} \\
    ${params.spike.enabled && params.spike.build ? "--spike_genome ${params.spike.build}" : ""} \\
    ${params.spike.enabled && params.spike.fasta ? "--spike_fasta ${params.spike.fasta}" : ""} \\
    ${params.spike.enabled && params.spike.index ? "--spike_index ${params.spike.index}" : ""} \\
    ${params.spike.enabled && params.spike.chroms ? "--spike_chroms ${params.spike.chroms}" : ""} \\
    --r1_orientation "${params.trimming.r1_orientation}" \\
    --output config.txt
    """
}
