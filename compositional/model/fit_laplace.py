"""Fit NBSR at its posterior mode and draw from the Laplace approximation.

Usage: fit_laplace.py --input DIR --out DIR --seed N [options]

Called by run_fit.R for the `laplace` algorithm. The input directory holds
Y.csv (features x samples, feature names in the first column) and X.csv (one
row per sample) with a column `trt`. 

Design: [intercept, trt columns], plus the dummies of the --block column
(first level dropped) when one is given. 
The --z-column columns enter the dispersion model, not the design. 
The last feature of Y.csv is the reference: its coefficients
are fixed at zero (NBSR's pivot, always on here), as in nbsr.stan.

Prior on beta: with --beta-prior fixed (the default), the sds given on the
command line, i.e. the Stan model's prior. With --beta-prior empirical, NBSR
elicits per-covariate sds from the data and those replace the command-line
sds, so the Laplace fit then no longer shares the Stan methods' prior;
laplace_fit.json records the sds actually used (beta_prior_sd_used).

NBSR must be installed in the running Python (e.g. `pip install -e ../nbsr`).
The imported package's path, version and git commit are recorded in
laplace_fit.json.

Outputs, in --out:
  beta_draws.bin     S x P x (J-1) float64, C order, little-endian
  laplace_fit.json   dims, layout, seed, settings, loss diagnostics, versions
plus NBSR's own files (nbsr_beta.csv, checkpoint.pth, hessian.npy, ...).
"""
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import click
import numpy as np
import pandas as pd
import torch

DRAWS_FILE = "beta_draws.bin"
FIT_INFO_FILE = "laplace_fit.json"
DRAW_CHUNK = 1000   # draws written per block, to bound memory

def import_nbsr():
    try:
        import nbsr
        from nbsr.fit import fit_once, hessian_filename
        from nbsr.nbsr_config import NBSRConfig
        from nbsr.prior import apply_prior, elicit_prior
    except ImportError as error:
        raise click.ClickException(f"Cannot import NBSR: {error}") from error
    return nbsr, fit_once, hessian_filename, NBSRConfig, elicit_prior, apply_prior


def package_version(name):
    try:
        from importlib.metadata import version
        return version(name)
    except Exception:  # noqa: BLE001 - provenance only
        return None


def git_provenance(path):
    """Commit and dirty flag of the git checkout containing `path`, or None (e.g. a non-editable install)."""
    def git(*args):
        return subprocess.run(["git", "-C", str(path), *args], capture_output=True, text=True,
                              check=True, timeout=30).stdout.strip()
    try:
        return {"commit": git("rev-parse", "HEAD"), "dirty": bool(git("status", "--porcelain", "--untracked-files=no"))}
    except Exception:  # noqa: BLE001 - provenance only
        return None


def design_columns(coldata_path, block):
    """Column names NBSR is given, the non-intercept design columns it will build from them (in its order),
    and the subset of those that come from `trt`. X.csv is read the way nbsr.fit.load_data reads it, and
    the design is built the same way (pd.get_dummies, first level dropped)."""
    coldata = pd.read_csv(coldata_path, na_filter=False, skipinitialspace=True)
    column_names = ["trt"] + ([block] if block else [])
    missing = [c for c in column_names if c not in coldata.columns]
    if missing:
        raise click.ClickException(f"X.csv has no column(s) {missing}.")
    if block and pd.api.types.is_numeric_dtype(coldata[block]):
        # pd.get_dummies only expands non-numeric columns: numeric labels would enter as one slope.
        raise click.ClickException(
            f"Block column {block!r} reads as numeric in X.csv, so NBSR would fit it as a continuous "
            "covariate instead of dummies. Write its levels as non-numeric labels.")
    if block and coldata[block].nunique() < 2:
        raise click.ClickException(f"Block column {block!r} has fewer than two levels.")
    design = list(pd.get_dummies(coldata[column_names], drop_first=True, dtype=int).columns)
    trt_design = set(pd.get_dummies(coldata[["trt"]], drop_first=True, dtype=int).columns)
    if not trt_design:
        raise click.ClickException("X.csv column trt has a single level: no treatment column to fit.")
    return list(column_names), design, trt_design


@click.command()
@click.option("--input", "input_dir", type=click.Path(exists=True, file_okay=False), required=True,
              help="Directory with Y.csv and X.csv as written by run_fit.R.")
@click.option("--out", "out_dir", type=click.Path(file_okay=False), required=True)
@click.option("--seed", type=int, required=True,
              help="Seeds the Adam initialisation and the Laplace draws (the unit's fit seed).")
@click.option("--iterations", type=int, default=20000, show_default=True, help="Adam iterations.")
@click.option("--lr", type=float, default=0.05, show_default=True, help="Adam learning rate.")
@click.option("--draws", type=int, default=16000, show_default=True,
              help="Draws of beta from N(beta_hat, -H^-1).")
@click.option("--runs", type=int, default=1, show_default=True,
              help="Independent initialisations (seed, seed+1, ...); the best log posterior is kept.")
@click.option("--beta-prior-sd", type=float, required=True,
              help="Prior sd of the treatment row(s) of beta: sqrt(sigma_beta2) of the Stan model.")
@click.option("--intercept-prior-sd", type=float, default=None,
              help="Prior sd of the intercept row of beta; default: --beta-prior-sd.")
@click.option("--block", default=None,
              help="Column of X.csv holding a blocking factor; its dummies (first level dropped) follow trt "
                   "in the design.")
@click.option("--block-prior-sd", type=float, default=None,
              help="Prior sd of every block-dummy row of beta; default: --beta-prior-sd.")
@click.option("--beta-prior", type=click.Choice(["fixed", "empirical"]), default="fixed", show_default=True,
              help="fixed: the command-line sds (--intercept-prior-sd, --beta-prior-sd, --block-prior-sd). "
                   "empirical, replacing those sds: NBSR's two-stage elicitation, a "
                   "diffuse fit (--stage1-prior-sd) then per-covariate sds matched to the --prior-quantile of "
                   "|beta| (nbsr.prior.elicit_prior); the main fit is warm-started from the diffuse one.")
@click.option("--prior-quantile", type=float, default=0.95, show_default=True,
              help="empirical only: |beta| quantile matched to the prior's tail.")
@click.option("--stage1-prior-sd", type=float, default=10.0, show_default=True,
              help="empirical only: prior sd of every covariate in the diffuse stage-1 fit.")
@click.option("--sigma-b", type=float, required=True,
              help="Prior sd of the coefficients on the dispersion covariates: sqrt(sigma_b2).")
@click.option("--b-pi-loc", type=float, required=True)
@click.option("--b-pi-scale", type=float, required=True)
@click.option("--sigma-bj-prior-sd", type=float, default=0.5, show_default=True,
              help="Half-normal scale of sigma_bj; 0.5 is the literal in nbsr.stan.")
@click.option("--z-column", "z_columns", multiple=True,
              help="Column of X.csv used as an external dispersion covariate (the method's dispersion_covariates).")
def main(input_dir, out_dir, seed, iterations, lr, draws, runs, beta_prior_sd, intercept_prior_sd, block,
         block_prior_sd, beta_prior, prior_quantile, stage1_prior_sd, sigma_b, b_pi_loc, b_pi_scale,
         sigma_bj_prior_sd, z_columns):
    nbsr, fit_once, hessian_filename, NBSRConfig, elicit_prior, apply_prior = import_nbsr()
    if intercept_prior_sd is None:
        intercept_prior_sd = beta_prior_sd
    if block_prior_sd is None:
        block_prior_sd = beta_prior_sd
    for name, value in [("--beta-prior-sd", beta_prior_sd), ("--intercept-prior-sd", intercept_prior_sd),
                        ("--block-prior-sd", block_prior_sd)]:
        if not value > 0:
            raise click.ClickException(f"{name} must be positive.")
    input_dir, out_dir = Path(input_dir), Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    if runs < 1 or draws < 1 or iterations < 1:
        raise click.ClickException("--runs, --draws and --iterations must be positive.")

    # One prior sd per design column (NBSR asserts this): intercept, then the trt
    # column(s) at --beta-prior-sd and the block dummies at --block-prior-sd.
    column_names, design, trt_design = design_columns(input_dir / "X.csv", block)
    covariates = ["Intercept"] + design
    prior_sd = [intercept_prior_sd] + [beta_prior_sd if c in trt_design else block_prior_sd for c in design]

    # One BLAS thread per task, as launch_jobs.sh sets for R. torch reads
    # OMP_NUM_THREADS itself; this makes the intent explicit.
    threads = int(os.environ.get("OMP_NUM_THREADS", "0") or 0)
    if threads > 0:
        torch.set_num_threads(threads)

    def config_for(path):
        return NBSRConfig(
            counts_path=input_dir / "Y.csv", coldata_path=input_dir / "X.csv", output_path=path,
            column_names=column_names, z_columns=list(z_columns), z_log=False, z_total_counts=False,
            b_pi_prior_mean=b_pi_loc, b_pi_prior_sd=b_pi_scale, sigma_bj_prior_sd=sigma_bj_prior_sd,
            sigma_b=sigma_b, dispersion_link="logit", feature_offsets=True,
            lr=lr, iterations=iterations, trended_dispersion=True, pivot=True,
            beta_prior="fixed", beta_prior_sd=list(prior_sd),   # one per entry of `covariates`
            prior_quantile=prior_quantile, stage1_prior_sd=stage1_prior_sd,
            use_cuda_if_available=False,
        )

    # Best of `runs` initialisations, each seeded so a rerun reproduces it.
    started = time.perf_counter()
    best = None
    for run_no in range(runs):
        run_seed = seed + run_no
        run_dir = out_dir if runs == 1 else out_dir / f"run{run_no}"
        torch.manual_seed(run_seed)
        np.random.seed(run_seed % (2 ** 32))
        config = config_for(run_dir)
        prior_sd_used = list(prior_sd)
        if beta_prior == "empirical":
            # Stage 1: diffuse fit, then per-covariate sds by quantile matching
            # (writes prior.json beside the fit); stage 2 is warm-started from it.
            prior = elicit_prior(config)
            config = apply_prior(config, prior)
            prior_sd_used = list(prior["beta_prior_sd"])
            torch.manual_seed(run_seed)
        loss_history, model = fit_once(config)
        if model.covariate_count != len(covariates):
            raise click.ClickException(f"NBSR built {model.covariate_count} design columns, expected "
                                       f"{len(covariates)} ({covariates}).")
        # NaN-aware: a diverged iteration must not decide which run is kept.
        finite = np.asarray(loss_history, dtype=np.float64)
        finite = finite[np.isfinite(finite)]
        best_loss = float(finite.min()) if finite.size else float("inf")
        print(f"run {run_no} (seed {run_seed}): best loss {best_loss:.4f}, "
              f"final loss {loss_history[-1]:.4f}")
        if not np.isfinite(best_loss):
            print(f"run {run_no}: no finite loss; skipped")
            continue
        if best is None or best_loss < best["best_loss"]:
            best = dict(run=run_no, seed=run_seed, dir=run_dir, model=model,
                        best_loss=best_loss, loss_history=loss_history, prior_sd_used=prior_sd_used)
    fit_seconds = time.perf_counter() - started
    if best is None:
        raise click.ClickException(f"None of the {runs} run(s) reached a finite loss.")
    if runs > 1:
        for f in best["dir"].iterdir():
            if f.is_file():
                shutil.copy2(f, out_dir / f.name)
        # The copied config.json still names the run directory; point it at out_dir.
        config_json = out_dir / "config.json"
        if config_json.is_file():
            with open(config_json) as fh:
                saved = json.load(fh)
            saved["output_path"] = str(out_dir)
            with open(config_json, "w") as fh:
                json.dump(saved, fh, indent=4, default=str)

    model = best["model"]
    loss_history = np.asarray(best["loss_history"], dtype=np.float64)
    if not np.isfinite(loss_history[-1]):
        raise click.ClickException("The fit ended with a non-finite loss.")

    # Draws from N(beta_hat, I^-1), I the negative Hessian of the log posterior
    # at the mode (over beta, with the dispersion model held at its mode). The
    # flat beta is covariate-major: index p * (J-1) + j.
    beta_hat = model.beta.detach().double().flatten()
    P, dim = model.covariate_count, model.dim
    I = torch.from_numpy(np.load(out_dir / hessian_filename)).double()
    if I.shape != (P * dim, P * dim):
        raise click.ClickException(f"Hessian has shape {tuple(I.shape)}, expected {(P * dim, P * dim)}.")
    try:
        L = torch.linalg.cholesky(I)
    except RuntimeError as error:
        raise click.ClickException(
            f"The negative Hessian is not positive definite ({error}); the fit did not reach a mode.") from error
    # Z is drawn whole and solved out of place, exactly as before, so the draws
    # for a given seed are bit-identical to earlier outputs; Z is freed, the
    # mean added in place and the transpose written in blocks, so peak memory
    # is two (P*(J-1), S) arrays rather than four.
    gen = torch.Generator().manual_seed(seed)
    Z = torch.randn(P * dim, draws, generator=gen, dtype=torch.float64)
    B = torch.linalg.solve_triangular(L.T, Z, upper=True)          # L^-T z ~ N(0, I^-1)
    del Z
    B += beta_hat.unsqueeze(1)
    with open(out_dir / DRAWS_FILE, "wb") as fh:
        for s0 in range(0, draws, DRAW_CHUNK):
            B[:, s0:s0 + DRAW_CHUNK].T.contiguous().numpy().astype("<f8", copy=False).tofile(fh)
    del B

    # The whole loss history is large and rarely read; keep its shape, plus
    # one convergence number: how much the best loss still improved during
    # the last tenth of the iterations. Adam at this learning rate bounces
    # around the mode rather than settling, so the final loss is not the
    # criterion; the best state is what was kept. A drop far above the
    # bounce (a few units) says the run was still descending.
    checkpoints = np.unique(np.linspace(0, len(loss_history) - 1, 21).astype(int))
    cut = max(int(0.9 * len(loss_history)), 1)
    if cut < len(loss_history):
        best_loss_drop_last_tenth = float(np.nanmin(loss_history[:cut]) - np.nanmin(loss_history[cut:]))
    else:   # a single iteration: no last tenth to compare
        best_loss_drop_last_tenth = 0.0
    info = {
        "draws_file": DRAWS_FILE,
        "dims": {"S": draws, "P": P, "J_minus_1": dim},
        "layout": "C order (S, P, J-1), float64 little-endian; beta flat index p*(J-1)+j",
        "seed": seed,
        "iterations": iterations, "lr": lr, "runs": runs, "best_run": best["run"],
        "best_run_seed": best["seed"],
        "best_loss": best["best_loss"], "final_loss": float(loss_history[-1]),
        "best_loss_drop_last_tenth": max(best_loss_drop_last_tenth, 0.0),
        "final_loss_minus_best": float(loss_history[-1]) - best["best_loss"],
        "loss_at": {int(i): float(loss_history[i]) for i in checkpoints},
        "beta_prior": beta_prior, "beta_prior_sd": beta_prior_sd, "intercept_prior_sd": intercept_prior_sd,
        "block": block, "block_prior_sd": block_prior_sd if block else None,
        "covariates": covariates,
        "beta_prior_sd_used": best["prior_sd_used"],      # one per entry of `covariates`
        "prior_quantile": prior_quantile, "stage1_prior_sd": stage1_prior_sd,
        "sigma_b": sigma_b,
        "b_pi_loc": b_pi_loc, "b_pi_scale": b_pi_scale, "sigma_bj_prior_sd": sigma_bj_prior_sd,
        "z_columns": list(z_columns),
        "fit_seconds": fit_seconds,
        "nbsr_file": str(Path(nbsr.__file__).resolve()),
        "nbsr_version": package_version("nbsr"),
        "nbsr_git": git_provenance(Path(nbsr.__file__).resolve().parent),
        "python": sys.version.split()[0],
        "package_versions": {"torch": torch.__version__, "numpy": np.__version__,
                             "pandas": package_version("pandas"), "scipy": package_version("scipy")},
    }
    with open(out_dir / FIT_INFO_FILE, "w") as fh:
        json.dump(info, fh, indent=2)
    print(f"Wrote {draws} Laplace draws of beta ({P} x {dim}) to {out_dir / DRAWS_FILE}")


if __name__ == "__main__":
    main()
