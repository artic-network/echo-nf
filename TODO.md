# TODO

- [ ] **Confirm the time-of-infection assumption.** `estimate_ascertainment()` (echo `ascertainment` branch) needs a time-of-infection density but the branch does not say which one to use. `main.nf` assumes exponential growth with `--growth_rate` (per year; default 0 gives a uniform density), with `t` measured back from sampling. Is this right?
- [ ] **Check/select the pipeline parameters.** Decide which parameters to expose in `nextflow_schema.json` and `nextflow.config`, which are required, and what the defaults should be. Currently required: `tree`, `latent_duration`, `infectious_duration`, `Re`, `offspring_dispersion`, `generation_mean`, `generation_var`, `sampling_delay_mean`, `sampling_delay_var`. Optional: `n_samples`, `CI`, `time_scale`, `growth_rate`, `n_steps`, `outdir`. Also confirm the units (durations in days, converted to years for the ascertainment call).
- [ ] **Decide on the outputs.** Currently each tree gets `<sample>.echo.csv` and `<sample>.ascertainment.csv`, combined into `echo_estimates.csv` and `ascertainment_estimates.csv`. Decide what to keep (e.g. text summary, plots, multi-tree/posterior support) and the final file names and columns.
- [ ] Pin the echo `ascertainment` branch to a commit SHA in the `Dockerfile` for reproducibility.
- [ ] Decide the container registry/name (`ghcr.io/rmcolq/echo-nf` is a placeholder) and push the image.
- [ ] Make the `test` profile enable Docker itself so GLACIER's Test launch works without also passing `standard`.
