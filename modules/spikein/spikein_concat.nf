process SPIKEIN_CONCAT {

    input:
    path main_fasta
    path spike_fasta

    output:
    path "combined.fa",  emit: combined_fasta
    path "spike.chroms", emit: spike_chroms

    script:
    """
    set -euo pipefail

    # 数据库 fasta 可能是未压缩 .fa/.fna，也允许 .gz；按后缀解压或直读
    decomp() {
      case "\$1" in
        *.gz) gunzip -cf "\$1" ;;
        *)    cat "\$1" ;;
      esac
    }

    decomp "${main_fasta}" > combined.fa

    decomp "${spike_fasta}" \\
      | awk -v prefix="spike_" '/^>/{print ">" prefix substr(\$0,2); next} {print}' >> combined.fa

    decomp "${spike_fasta}" \\
      | awk -v prefix="spike_" '/^>/{sub(/^>/,""); print prefix \$1}' > spike.chroms
    """
}
