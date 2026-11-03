process SINGLEBASE_COUNT {
    tag "${meta.sample}.${type}"

    input:
    tuple val(meta), path(plus_bigWig), path(minus_bigWig)
    tuple val(type), path(region_bed)

    output:
    tuple val(meta), path("${meta.sample}.${type}.counts.txt"), emit: counts

    script:
    """
    awk '\$6=="+"' ${region_bed} > plus.regions.bed
    awk '\$6=="-"' ${region_bed} > minus.regions.bed

    # 逐区域求和。bigWigAverageOverBed 输出列:
    # 1.name 2.size 3.covered(区域内有覆盖的碱基数, <size) 4.sum(区域内信号和) 5.mean0(sum/size) 6.mean(sum/covered)
    bigWigAverageOverBed ${plus_bigWig}  plus.regions.bed  plus.tab
    bigWigAverageOverBed ${minus_bigWig} minus.regions.bed minus.tab

    # int(x+0.5)=四舍五入，避免 float32 把 15 存成 14.9999 被 int 截成 14
    awk 'BEGIN{OFS="\\t"} {print \$1, \$2, int(\$4+0.5)}'  plus.tab  >  ${meta.sample}.${type}.counts.txt
    awk 'BEGIN{OFS="\\t"} {print \$1, \$2, int(-\$4+0.5)}' minus.tab >> ${meta.sample}.${type}.counts.txt

    sort -k1,1 ${meta.sample}.${type}.counts.txt -o ${meta.sample}.${type}.counts.txt
    """
}
