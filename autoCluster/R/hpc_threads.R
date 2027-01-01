# ============================================================================
# hpc_threads.R — Cluster-Aware Core Detection (SLURM/PBS/SGE/cgroups) and
# Scoped Runtime BLAS (FlexiBLAS / OpenBLAS / MKL / BLIS) + OpenMP Control
# ============================================================================

.hpc_parse_pos_int <- function(val) {
  if (is.null(val) || !length(val)) return(NA_integer_)
  s <- trimws(as.character(val[1L]))
  if (!nzchar(s)) return(NA_integer_)
  # Handle nested OpenMP syntax like "8,1"
  s <- strsplit(s, "[,;:\\s]+", perl = TRUE)[[1L]][1L]
  n <- suppressWarnings(as.integer(s))
  if (is.na(n) || n < 1L) NA_integer_ else n
}

# Read Linux cgroup v2 or v1 CPU quota (returns NA_integer_ on Win/Mac or uncapped)
.hpc_cgroup_cores <- function() {
  if (!identical(.Platform$OS.type, "unix")) return(NA_integer_)
  # cgroup v2: /sys/fs/cgroup/cpu.max -> "<quota> <period>" or "max <period>"
  if (file.exists("/sys/fs/cgroup/cpu.max")) {
    ln <- tryCatch(readLines("/sys/fs/cgroup/cpu.max", n = 1L, warn = FALSE),
                   error = function(e) "")
    parts <- strsplit(trimws(ln), "\\s+")[[1L]]
    if (length(parts) >= 2L && parts[1L] != "max") {
      q <- suppressWarnings(as.numeric(parts[1L]))
      p <- suppressWarnings(as.numeric(parts[2L]))
      if (is.finite(q) && is.finite(p) && q > 0 && p > 0) {
        return(max(1L, as.integer(floor(q / p))))
      }
    }
  }
  # cgroup v1: cpu.cfs_quota_us / cpu.cfs_period_us
  qf <- "/sys/fs/cgroup/cpu/cpu.cfs_quota_us"
  pf <- "/sys/fs/cgroup/cpu/cpu.cfs_period_us"
  if (file.exists(qf) && file.exists(pf)) {
    q <- suppressWarnings(as.numeric(tryCatch(readLines(qf, n = 1L, warn = FALSE), error = function(e) NA)))
    p <- suppressWarnings(as.numeric(tryCatch(readLines(pf, n = 1L, warn = FALSE), error = function(e) NA)))
    if (is.finite(q) && is.finite(p) && q > 0 && p > 0) {
      return(max(1L, as.integer(floor(q / p))))
    }
  }
  NA_integer_
}

# Cluster-, container-, and R-CMD-check-safe default thread count.
# Respects SLURM (SLURM_CPUS_PER_TASK / SLURM_CPUS_ON_NODE), OMP_NUM_THREADS,
# PBS, SGE, Linux cgroup quotas, and polite VSC login-node limits before falling
# back to physical CPU cores on personal workstations.
.hpc_available_cores <- function() {
  chk <- nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
  cg <- .hpc_cgroup_cores()

  env_vars <- c("SLURM_CPUS_PER_TASK", "OMP_NUM_THREADS", "SLURM_CPUS_ON_NODE",
                "PBS_NUM_PPN", "PBS_NP", "NSLOTS", "MC_CORES")
  sched <- NA_integer_
  for (ev in env_vars) {
    v <- .hpc_parse_pos_int(Sys.getenv(ev, ""))
    if (!is.na(v)) { sched <- v; break }
  }
  if (is.na(sched)) {
    mc_opt <- .hpc_parse_pos_int(getOption("mc.cores", NULL))
    if (!is.na(mc_opt)) sched <- mc_opt
  }

  if (!is.na(sched)) {
    n <- if (!is.na(cg)) min(sched, cg) else sched
    if (chk) n <- min(n, 2L)
    return(max(1L, as.integer(n)))
  }

  if (!is.na(cg)) {
    n <- cg
    if (chk) n <- min(n, 2L)
    return(max(1L, as.integer(n)))
  }

  # Workstation or login node: prefer physical cores (avoids hyperthread contention)
  n_phys <- suppressWarnings(tryCatch(parallel::detectCores(logical = FALSE),
                                      error = function(e) NA_integer_))
  if (is.na(n_phys) || n_phys < 1L) {
    n_log <- suppressWarnings(tryCatch(parallel::detectCores(logical = TRUE),
                                       error = function(e) 1L))
    n_phys <- if (is.na(n_log) || n_log < 1L) 1L else max(1L, as.integer(round(n_log / 2)))
  }
  n <- max(1L, as.integer(n_phys))
  # Polite cap on shared HPC login nodes (no SLURM_JOB_ID present)
  if (nzchar(Sys.getenv("VSC_HOME", "")) && !nzchar(Sys.getenv("SLURM_JOB_ID", ""))) {
    n <- min(n, 4L)
  }
  if (chk) n <- min(n, 2L)
  n
}

# Optimal BLAS thread ceiling for a given ncores (avoids NUMA barrier stalls on
# 192-core dual-socket nodes while saturating local OpenBLAS and VSC FlexiBLAS).
.hpc_blas_cap <- function(ncores) {
  n <- max(1L, as.integer(ncores))
  min(n, 32L)
}

# Scoped runtime BLAS (FlexiBLAS/OpenBLAS/MKL/BLIS) + OpenMP thread setter.
# Pair with `on.exit(.hpc_restore_threads(prev), add = TRUE)`.
.hpc_with_threads <- function(blas = 0L, openmp = 0L) {
  tryCatch(
    hpc_threads_cpp(blas = max(0L, as.integer(blas)),
                    openmp = max(0L, as.integer(openmp))),
    error = function(e) NULL
  )
}

.hpc_restore_threads <- function(prev) {
  if (is.null(prev) || !is.list(prev)) return(invisible(NULL))
  b <- if (!is.null(prev$blas) && !is.na(prev$blas) && prev$blas >= 1L) as.integer(prev$blas) else 0L
  o <- if (!is.null(prev$openmp) && !is.na(prev$openmp) && prev$openmp >= 1L) as.integer(prev$openmp) else 0L
  if (b > 0L || o > 0L) {
    tryCatch(hpc_threads_cpp(blas = b, openmp = o), error = function(e) NULL)
  }
  invisible(NULL)
}
