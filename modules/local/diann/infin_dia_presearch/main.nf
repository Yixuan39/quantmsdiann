process INFIN_DIA_PRESEARCH {
    tag "${emit_library ? fasta.name : (ms_files instanceof List ? ms_files[0] : ms_files).baseName}"
    label 'process_high'
    label 'diann'
    label 'error_retry'

    // DIA-NN cannot read a symlinked Thermo .raw; only the MS files are copied, in the script.
    stageInMode 'symlink'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://ghcr.io/bigbio/diann-public-sif:1.8.1' :
        'ghcr.io/bigbio/diann-public:1.8.1' }"

    input:
    path(ms_files)
    path(fasta)
    path(diann_config)
    val(is_dda)
    path(diann_license)  // optional: DIA-NN Enterprise license key (pass [] when not used)
    val(emit_library)    // true: single-task library output; false: shard-only *.pre.quant output

    output:
    path "*.pre.quant", emit: pre_quant
    path "infindia_library.parquet", optional: true, emit: library
    path "*infindia_presearch.log", emit: log
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // Strip flags managed by the pipeline from extra_args to prevent silent conflicts.
    // Blocked flags are defined centrally in lib/BlockedFlags.groovy — edit there, not here.
    args = BlockedFlags.strip('INFIN_DIA_PRESEARCH', args, log)

    def file_list = ms_files instanceof List ? ms_files : [ms_files]
    def log_name = emit_library ? "infindia_presearch.log" : "${file_list[0].baseName}_infindia_presearch.log"
    def out_lib_name = emit_library ? "infindia_library.parquet" : "shard_infindia_library.parquet"
    def expected_prequants = file_list.collect { f -> "'${f.name.replace('.', '_')}.pre.quant'" }.join(' ')

    // SDRF values in diann_config.cfg (ppm tolerances, m/z scan ranges) take precedence;
    // pipeline params fill in any flag the SDRF does not specify. --pre-search needs fixed mass accuracies.
    fallback_params = [
        '--mass-acc'    : params.mass_acc_ms2,
        '--mass-acc-ms1': params.mass_acc_ms1,
        '--min-pr-mz'   : params.min_pr_mz,
        '--max-pr-mz'   : params.max_pr_mz,
        '--min-fr-mz'   : params.min_fr_mz,
        '--max-fr-mz'   : params.max_fr_mz,
    ].findAll { _flag, value -> value != null && value != '' }
     .collect { flag, value -> "${flag} ${value}" }
     .join(' ')

    met_excision = params.met_excision ? "--met-excision" : ""
    scoring_mode = params.scoring_mode == 'proteoforms' ? '--proteoforms' :
                         params.scoring_mode == 'peptidoforms' ? '--peptidoforms' : ''
    aa_eq = params.aa_eq ? '--aa-eq' : ''
    strip_unknown_mods = params.strip_unknown_mods ? "--strip-unknown-mods" : ""
    diann_tims_sum = params.tims_sum ? "--quant-tims-sum" : ""
    diann_im_window = params.im_window ? "--im-window $params.im_window" : ""
    diann_dda_flag = is_dda ? "--dda" : ""
    diann_light_models = params.light_models ? "--light-models" : ""
    diann_channel_run_norm = params.channel_run_norm ? "--channel-run-norm" : ""
    diann_channel_spec_norm = params.channel_spec_norm ? "--channel-spec-norm" : ""
    kb = params.enable_kb ? "--kb" : ""
    pre_select_flag = params.pre_select ? "--pre-select $params.pre_select" : ""
    // DIA-NN Enterprise license; falls back to a key next to the binary when no path is provided
    license_arg = diann_license ? "--license ${diann_license}" : ""

    // Pass only the two values VersionUtils reads so Nextflow does not hash the entire params
    // map (including launch-time trace_report_suffix), preserving -resume task caching.
    def stage_raw = VersionUtils.isNativeRawMode(params.mzml_convert, params.diann_version)
    def stage_list = file_list.findAll { f -> stage_raw || f.name.toString().toLowerCase().endsWith('.d') }
    stage_ms_files = stage_list ?
        stage_list.collect { f ->
            "if [ -L '${f}' ]; then cp -rL '${f}' '${f}.__staged' && rm -f '${f}' && mv '${f}.__staged' '${f}'; fi"
        }.join('\n    ') : ':'

    // No --fasta-search/--predictor: these would predict the whole FASTA before the pre-search.
    """
    ${stage_ms_files}
    cfg_norm=" \$(tr '\\n\\t' '  ' < ${diann_config}) "
    fallback_args=""
    set -- _ ${fallback_params}
    shift
    while [ \$# -ge 2 ]; do
        case "\$cfg_norm" in
            *" \$1 "*) echo "INFIN_DIA_PRESEARCH: \$1 from the SDRF (diann_config.cfg) is used; params value \$2 is not" >&2 ;;
            *) fallback_args="\$fallback_args \$1 \$2" ;;
        esac
        shift 2
    done

    set +e
    diann   `cat ${diann_config}` \\
            \$fallback_args \\
            --f ${file_list.join(' --f ')} \\
            --fasta ${fasta} \\
            --temp ./ \\
            --pre-search \\
            ${pre_select_flag} \\
            --gen-spec-lib \\
            --out-lib ${out_lib_name} \\
            --missed-cleavages $params.allowed_missed_cleavages \\
            --min-pep-len $params.min_peptide_length \\
            --max-pep-len $params.max_peptide_length \\
            --min-pr-charge $params.min_precursor_charge \\
            --max-pr-charge $params.max_precursor_charge \\
            --var-mods $params.max_mods \\
            --threads ${task.cpus} \\
            --verbose $params.debug_level \\
            ${scoring_mode} \\
            ${aa_eq} \\
            ${strip_unknown_mods} \\
            ${kb} \\
            ${license_arg} \\
            ${diann_light_models} \\
            ${diann_tims_sum} \\
            ${diann_im_window} \\
            ${diann_channel_run_norm} \\
            ${diann_channel_spec_norm} \\
            ${met_excision} \\
            ${diann_dda_flag} \\
            ${args} \\
            2>&1 | tee ${log_name}
    diann_rc=\${PIPESTATUS[0]}
    set -e

    if [ -f report.log.txt ]; then
        cp report.log.txt ${log_name}
    fi

    for pq in ${expected_prequants}; do
        if [ ! -s "\$pq" ]; then
            echo "INFIN_DIA_PRESEARCH: missing or empty expected pre-search quant file \$pq (diann exit \$diann_rc)" >&2
            exit "\${diann_rc:-1}"
        fi
    done

    if [ "\$diann_rc" -ne 0 ]; then
        if [ "${emit_library}" = "false" ] && grep -q "Quantification information saved to" ${log_name} && grep -q "WARNING: library is empty, cannot perform the second MBR pass" ${log_name}; then
            echo "INFIN_DIA_PRESEARCH: shard saved valid .pre.quant files with 0 single-shard 1%-FDR precursors; deferring library assembly to ASSEMBLE_INFIN_DIA_LIBRARY." >&2
        else
            exit "\$diann_rc"
        fi
    fi

    if [ "${emit_library}" = "false" ]; then
        rm -f shard_infindia_library.parquet* report-first-pass*
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        DIA-NN: \$(diann 2>&1 | grep "DIA-NN" | grep -oP "\\d+\\.\\d+(\\.\\w+)*(\\.[\\d]+)?")
    END_VERSIONS
    """
}
