#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * ECHO (MAGPIE-SFU/echo, `ascertainment` branch): estimate cryptic cases (ECHO-A/B/C)
 * and infection ascertainment for timed phylogenetic trees.
 *
 * Units: the tree's branch lengths are in `time_scale`. Epidemiological durations are in DAYS
 * (as the echo() function expects) and are converted to YEARS for estimate_ascertainment(),
 * which evaluates its gamma distributions on the tree height in years.
 */

process ECHO {
    tag "$sample"

    input:
    tuple val(sample), path(tree)

    output:
    path "${sample}.echo.csv",          emit: echo
    path "${sample}.ascertainment.csv", emit: ascertainment

    script:
    def n = params.n_samples ?: 'NULL'
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages({ library(echo); library(ape) })

    phy <- ape::read.tree("${tree}")
    if (inherits(phy, "multiPhylo")) stop("Multiple trees per file are not supported; supply one tree per file.")
    n_samples <- ${n}
    if (is.null(n_samples)) n_samples <- ape::Ntip(phy)

    res <- echo::echo(phy, n_samples = n_samples,
                      latent_duration = ${params.latent_duration},
                      infectious_duration = ${params.infectious_duration},
                      Re = ${params.Re}, time_scale = "${params.time_scale}", CI = ${params.CI})
    utils::write.csv(cbind(sample = "${sample}", n_samples = n_samples, echo::extract_df(res)),
                     "${sample}.echo.csv", row.names = FALSE)

    # tree height (root to furthest tip) in years
    height <- max(ape::node.depth.edgelength(phy))
    if ("${params.time_scale}" == "days") height <- height / 365.25

    d <- 365.25  # days per year
    # time-of-infection density on [0, height] (t = time before sampling): exponential growth, or uniform if rate ~ 0
    toi <- list(
      fn = function(t, pars) {
        if (abs(pars\$r) < 1e-12) rep(1 / pars\$H, length(t))
        else exp(pars\$r * (pars\$H - t)) * pars\$r / (exp(pars\$r * pars\$H) - 1)
      },
      pars = list(r = ${params.growth_rate}, H = height))
    Re_const <- ${params.Re}
    asc <- echo::estimate_ascertainment(
      res, heights = height, toi_distributions = list(toi),
      offspring_distribution = list(Re = function(t) rep(Re_const, length(t)), k = ${params.offspring_dispersion}),
      generation_interval = list(mean = ${params.generation_mean} / d, var = ${params.generation_var} / d^2),
      sampling_delay      = list(mean = ${params.sampling_delay_mean} / d, var = ${params.sampling_delay_var} / d^2),
      n_steps = ${params.n_steps})
    utils::write.csv(cbind(sample = "${sample}", height_years = height, asc),
                     "${sample}.ascertainment.csv", row.names = FALSE)
    """

    stub:
    """
    echo "sample,n_samples,estimator,point,LB,UB" > ${sample}.echo.csv
    echo "sample,height_years,N,Epi,pi,pE" > ${sample}.ascertainment.csv
    """
}

process COMBINE {
    tag "$name"

    input:
    tuple val(name), path(csvs)

    output:
    path "${name}.csv"

    script:
    """
    head -n1 ${csvs[0]} > ${name}.csv
    for f in ${csvs}; do tail -n +2 \$f >> ${name}.csv; done
    """
}

workflow {
    if (!params.tree) error "--tree is required (Newick file or glob, with branch lengths)"
    def required = ['latent_duration', 'infectious_duration', 'Re', 'offspring_dispersion',
                    'generation_mean', 'generation_var', 'sampling_delay_mean', 'sampling_delay_var']
    required.each { p -> if (params[p] == null) error "--${p} is required" }

    ECHO(Channel.fromPath(params.tree, checkIfExists: true).map { f -> tuple(f.simpleName, f) })

    COMBINE(
        ECHO.out.echo.collect().map { tuple('echo_estimates', it) }
            .mix(ECHO.out.ascertainment.collect().map { tuple('ascertainment_estimates', it) })
    )
}
