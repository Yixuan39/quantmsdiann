process ASSEMBLE_INFIN_DIA_LIBRARY {
    tag "$fasta.name"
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
    path("quant/*")
    path(fasta)
    path(diann_config)
    val(is_dda)
    path(diann_license)  // optional: DIA-NN Enterprise license key (pass [] when not used)

    output:
    path "infindia_library.parquet", emit: library
    path "assemble_infindia_library.log", emit: log
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    args = BlockedFlags.strip('ASSEMBLE_INFIN_DIA_LIBRARY', args, log)

    def file_list = ms_files instanceof List ? ms_files : [ms_files]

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
    license_arg = diann_license ? "--license ${diann_license}" : ""

    def stage_raw = VersionUtils.isNativeRawMode(params.mzml_convert, params.diann_version)
    def stage_list = file_list.findAll { f -> stage_raw || f.name.toString().toLowerCase().endsWith('.d') }
    stage_ms_files = stage_list ?
        stage_list.collect { f ->
            "if [ -L '${f}' ]; then cp -rL '${f}' '${f}.__staged' && rm -f '${f}' && mv '${f}.__staged' '${f}'; fi"
        }.join('\n    ') : ':'

    """
    ${stage_ms_files}
    cfg_norm=" \$(tr '\\n\\t' '  ' < ${diann_config}) "
    fallback_args=""
    set -- _ ${fallback_params}
    shift
    while [ \$# -ge 2 ]; do
        case "\$cfg_norm" in
            *" \$1 "*) echo "ASSEMBLE_INFIN_DIA_LIBRARY: \$1 from the SDRF (diann_config.cfg) is used; params value \$2 is not" >&2 ;;
            *) fallback_args="\$fallback_args \$1 \$2" ;;
        esac
        shift 2
    done

    diann   `cat ${diann_config}` \\
            \$fallback_args \\
            --f ${file_list.join(' --f ')} \\
            --fasta ${fasta} \\
            --temp ./quant/ \\
            --use-quant \\
            --pre-search \\
            ${pre_select_flag} \\
            --gen-spec-lib \\
            --out-lib infindia_library.parquet \\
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
            2>&1 | tee assemble_infindia_library.log

    if [ -f report.log.txt ]; then
        cp report.log.txt assemble_infindia_library.log
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        DIA-NN: \$(diann 2>&1 | grep "DIA-NN" | grep -oP "\\d+\\.\\d+(\\.\\w+)*(\\.[\\d]+)?")
    END_VERSIONS
    """
}
