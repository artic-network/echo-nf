#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * ECHO (MAGPIE-SFU/echo, `ascertainment` branch): estimate cryptic cases (ECHO-A/B/C)
 * and infection ascertainment for timed phylogenetic trees.
 *
 * Units: the tree's branch lengths are in years. Epidemiological durations are in days
 * (as the echo() function expects) and are converted to years for estimate_ascertainment(),
 * which evaluates its gamma distributions on the tree height in years.
 */

process ECHO {
    tag "$sample"

    publishDir "${params.outdir}", mode:'copy'

    input:
    tuple val(sample), path(tree)

    output:
    path "${sample}.echo.csv",          emit: echo
    path "${sample}.ascertainment.csv", emit: ascertainment

    script:
    def n = params.n_samples ?: 'NULL'
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages({ library(echo); library(ape); library(dplyr); library(tidyr); library(magrittr) })

    parse_spec <- function(x) {
      stopifnot(is.character(x), length(x) == 1, !is.na(x))
      x <- gsub("\\\\s+", "", x)

      num  <- "[-+]?(?:\\\\d+\\\\.?\\\\d*|\\\\.\\\\d+)(?:[eE][-+]?\\\\d+)?"
      date <- "\\\\d{4}-\\\\d{2}-\\\\d{2}"
      full <- paste0("^(?:", num, ",", date, ";)*", num, "\\\$")

      if (!grepl(full, x, perl = TRUE))
        stop("Cannot parse '", x, "': expected 'f' or 'f,yyyy-mm-dd;...;f'",
            call. = FALSE)

      items <- strsplit(x, ";", fixed = TRUE)[[1]]
      n     <- length(items)

      pairs <- strsplit(items[-n], ",", fixed = TRUE)
      value <- as.numeric(c(vapply(pairs, `[`, "", 1), items[n]))
      date  <- lubridate::ymd(c(vapply(pairs, `[`, "", 2), NA))

      if (anyNA(date[-n]))
        stop("Invalid calendar date in '", x, "'", call. = FALSE)

      data.frame(value = value, date = date)
    }

    Re_df <- parse_spec("${params.Re}")
    if(nrow(Re_df) == 1) {
      Re_fn <- function(t) return(Re_df\$value[1])
    } else{
      breaks <- Re_df\$date[-nrow(Re_df)]
      if (is.unsorted(breaks, strictly = TRUE))
        stop("Dates must be strictly increasing", call. = FALSE)
      
      d <- rev(as.numeric(lubridate::ymd("${params.end_date}") - breaks))
      Re_fn <- function(t) Re_df\$value[nrow(Re_df) - findInterval(t, d)]
    }

    phy <- ape::read.nexus("${tree}")
    states <- RBeast::parse_beast_log("${params.logfile}")
    n_samples <- ${n}
    burn_in <- ${params.burn_in}
    n_trees <- ${params.n_trees}
    if (is.null(n_samples)) n_samples <- ape::Ntip(phy[[1]])
    if(is.null(burn_in)) burn_in <- ceiling(0.1*length(phy))
    if(is.null(n_trees)) n_trees <- ceiling(0.1*length(phy)) 

    
    set.seed(1)
    inds <- sample((burn_in+1):nrow(states), size=n_trees, replace=F)

    res <- echo::echo(phy[inds], n_samples = n_samples,
                      latent_duration = ${params.latent_duration},
                      infectious_duration = ${params.infectious_duration},
                      Re = NA, CI = ${params.CI})
    utils::write.csv(cbind(sample = "${sample}", n_samples = n_samples, echo::extract_df(res)),
                     "${sample}.echo.csv", row.names = FALSE)

    # tree height (root to furthest tip) in years
    height <- sapply(phy[inds], function(x) max(ape::node.depth.edgelength(x)))

    if("${params.tree_prior}" == "SkyGrid") {
      eps_all <- lapply(inds, function(i) {
        states |>
          slice(i) |>
          select(c(state, skygrid.cutOff, contains("logPopSize"))) |>
          pivot_longer(-c(state,skygrid.cutOff), values_to="logSize", names_to="week", names_prefix="skygrid.logPopSize", names_transform=list(week=as.numeric)) |>
          mutate(interval_length = skygrid.cutOff * 365.25 / (max(week) - 1),
                Size = exp(logSize),
                tau = as.numeric(week) * interval_length,
                P = Size / (interval_length * sum(Size))) |>
          select(tau, logSize, Size, P) |>
          as.matrix()
      })

      ft_eps <- Vectorize(function(t, pars) {
        return(pars\$eps[min(which(pars\$eps[,"tau"]>=t)), "P"])
      }, vectorize.args="t")

      toi <- lapply(eps_all, function(m) list(fn=ft_eps, pars=list(eps=m)))
    } else if("${params.tree_prior}" == "Exponential growth coalescent") {
      ft_ecg <- Vectorize(function(t, pars) {
        return(exp(pars\$r*(pars\$t_max-t)) /((exp(pars\$r*pars\$t_max)-1)/pars\$r))
      }, vectorize.args="t")

      toi <- lapply(seq_along(inds), function(i) {
        return(list(fn=ft_ecg, pars=list(r=states\$growthRate[inds[i]], t_max=height[i])))
      })
    }
    

    asc <- echo::estimate_ascertainment(
      res, heights = height, toi_distributions = toi,
      offspring_distribution = list(Re = Re_fn, k = ${params.offspring_dispersion}),
      generation_interval = list(mean = ${params.generation_mean}, var = ${params.generation_var}),
      sampling_delay      = list(mean = ${params.sampling_delay_mean}, var = ${params.sampling_delay_var}),
      n_steps = ${params.n_steps})
    utils::write.csv(cbind(sample = "${sample}", height = height, asc),
                     "${sample}.ascertainment.csv", row.names = FALSE)
    """

    stub:
    """
    echo "sample,n_samples,estimator,point,LB,UB" > ${sample}.echo.csv
    echo "sample,height,N,Epi,pi,pE" > ${sample}.ascertainment.csv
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
    if (!params.tree) error "--tree is required (.trees file)"
    def required = ['latent_duration', 'infectious_duration', 'Re', 'offspring_dispersion',
                    'generation_mean', 'generation_var', 'sampling_delay_mean', 'sampling_delay_var']
    required.each { p -> if (params[p] == null) error "--${p} is required" }

    ECHO(Channel.fromPath(params.tree, checkIfExists: true).map { f -> tuple(f.simpleName, f) })

    COMBINE(
        ECHO.out.echo.collect().map { tuple('echo_estimates', it) }
            .mix(ECHO.out.ascertainment.collect().map { tuple('ascertainment_estimates', it) })
    )
}
