# Run from the repository root with Rscript benchmark/simulation_causfate.R [case|all]
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
benchmark_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
source(file.path(benchmark_dir, "benchmark_functions.R"))
simulation_dir <- file.path(dirname(benchmark_dir), "reproduction", "simulations")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply one graph ID (e.g. Tree_3) or all.")
requested <- if (length(args)) args[[1L]] else "Tree_3"
families <- c("Disconnected", "Sparse", "Tree", "Dense")
cases <- expand.grid(family = families, n_nodes = 3:9, stringsAsFactors = FALSE)
cases$id <- paste(cases$family, cases$n_nodes, sep = "_")
if (requested != "all") {
  if (!requested %in% cases$id) stop("Unknown graph ID: ", requested)
  cases <- cases[cases$id == requested, , drop = FALSE]
}

root <- Sys.getenv("CAUSFATE_ROOT", "A")
if (tolower(root) %in% c("none", "null")) root <- NULL
ugMethod <- match.arg(Sys.getenv("CAUSFATE_SKELETON", "slopcor"), c("slopcor", "cmi2ni"))
seed <- 42L
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
root_tag <- if (is.null(root)) "root-free" else paste0("root-", root)
output_dir <- Sys.getenv("CAUSFATE_OUTPUT_DIR", file.path(benchmark_dir, "results"))
results <- file.path(output_dir, ugMethod, root_tag)
dir.create(results, recursive = TRUE, showWarnings = FALSE)
node_col <- setNames(c("#999898", "#C69C6D", "#FCEE21", "#29ABE2", "#D88176",
                       "#6896E9", "#8CC63F", "#838BC5", "#FCCF2E"), LETTERS[1:9])

for (i in seq_len(nrow(cases))) {
  id <- cases$id[i]
  sim <- generateSimulationData(cases$n_nodes[i], tolower(cases$family[i]), seed, simulation_dir)
  fit <- fitSimulationGraph(sim, file.path(output_dir, "candidates"), id, root, seed,
                            overwrite = FALSE, ugMethod = ugMethod)
  result <- list(ref = sim$ref_net, CausFate = fit$dag)
  attr(result, "example_config") <- fit$settings
  saveRDS(result, file.path(results, paste0(id, ".rds")))
  plotBenchmarkStructures(result, file.path(results, paste0(id, ".pdf")), id,
                          c(ref = "Reference", CausFate = "CausFate"), node_col)
  message(id, " | reference arcs = ", bnlearn::narcs(result$ref),
          " | CausFate arcs = ", bnlearn::narcs(result$CausFate))
}
