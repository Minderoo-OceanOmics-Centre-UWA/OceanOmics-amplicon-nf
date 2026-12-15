process CHECK_READCOUNTS {
    tag "$prefix1"
    label 'process_low'
    container 'ubuntu:20.04'

    input:
    tuple val(prefix1), path(raw_stats)
    tuple val(prefix2), path(assigned_stats)
    tuple val(prefix3), path(unknown_stats)

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    export raw_reads=\$(tail -n +2 ${raw_stats} | awk '{print \$4}' | sed 's/,//g' | awk '{sum += \$1} END {print sum}')
    export ass_reads=\$(tail -n +2 ${assigned_stats} | awk '{print \$4}' | sed 's/,//g' | awk '{sum += \$1} END {print sum}')
    export unk_reads=\$(tail -n +2 ${unknown_stats} | awk '{print \$4}' | sed 's/,//g' | awk '{sum += \$1} END {print sum}')
    dmx_reads=\$((ass_reads + unk_reads))
    missing_reads=\$((raw_reads - dmx_reads))
    prop_missing=\$(awk -v x="\$missing_reads" -v y="\$raw_reads" 'BEGIN { printf "%.2f\\n", x / y }')

    if awk "BEGIN {exit !(\$prop_missing > 0.01)}"; then
        echo "Error: Lots of reads (over 1%) were lost after demultiplexing. It's possible that Cutadapt needs more memory." >&2
        exit 1
    fi
    """
}
