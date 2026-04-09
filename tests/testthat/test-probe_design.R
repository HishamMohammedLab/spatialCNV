# Tests for probe_design.R and gene_mapping.R modules

test_that("create_pancancer_probes loads breast cancer regions", {
  # This should work with the built-in data
  probes <- create_pancancer_probes("breast")

  expect_s3_class(probes, "spatialCNV_probes")
  expect_gt(nrow(probes), 0)

  # Check structure
  expect_true("probe_id" %in% names(probes))
  expect_true("chr" %in% names(probes))
  expect_true("event_type" %in% names(probes))

  # Check we got both GAIN and LOSS probes
  expect_true("GAIN" %in% probes$event_type)
  expect_true("LOSS" %in% probes$event_type)

  # Check known breast cancer regions are present
  expect_true(any(grepl("1q", probes$probe_id)))
  expect_true(any(grepl("11q13", probes$probe_id)))
})

test_that("create_pancancer_probes respects min_frequency filter", {
  probes_all <- create_pancancer_probes("breast", min_frequency = 0)
  probes_filtered <- create_pancancer_probes("breast", min_frequency = 30)

  expect_gte(nrow(probes_all), nrow(probes_filtered))
})

test_that("create_pancancer_probes errors on unsupported cancer type", {
  expect_error(
    create_pancancer_probes("lung"),
    "Unsupported cancer type"
  )
})

test_that("create_guided_probes handles example genetics report", {
  # Load example report
  report_path <- system.file("extdata", "example_genetics_report.csv", package = "spatialCNV")

  # Skip if package not installed (running tests during development)
  if (report_path == "") {
    report_path <- "inst/extdata/example_genetics_report.csv"
    if (!file.exists(report_path)) {
      skip("Example genetics report not found")
    }
  }

  report <- read.csv(report_path)

  # Create probes
  probes <- create_guided_probes(report, use_cytoband = TRUE)

  # Check structure
  expect_s3_class(probes, "spatialCNV_probes")
  expect_true("probe_id" %in% names(probes))
  expect_true("chr" %in% names(probes))
  expect_true("event_type" %in% names(probes))

  # Check we got both GAIN and LOSS probes
  expect_true("GAIN" %in% probes$event_type)
  expect_true("LOSS" %in% probes$event_type)
})

test_that("create_guided_probes validates required columns", {
  bad_report <- data.frame(
    gene = "CCND1",
    chromosome = "chr11"  # Wrong column name, missing event_type
  )

  expect_error(
    create_guided_probes(bad_report),
    "Missing required columns"
  )
})

test_that("create_tiling_probes respects min_genes filter", {
  # Create mock gene_coords
  gene_coords <- data.frame(
    gene = paste0("GENE", 1:50),
    chr = c(rep("chr1", 30), rep("chr2", 20)),
    start = c(seq(1e6, 30e6, length.out = 30), seq(1e6, 20e6, length.out = 20)),
    end = c(seq(1e6, 30e6, length.out = 30), seq(1e6, 20e6, length.out = 20)) + 10000,
    stringsAsFactors = FALSE
  )

  probes <- create_tiling_probes(gene_coords, bin_size_mb = 10, min_genes = 3)

  # All probes should have >= 3 genes
  expect_true(all(probes$n_genes >= 3))
  expect_s3_class(probes, "spatialCNV_probes")
})

test_that("combine_probes merges probe sets", {
  probes1 <- create_pancancer_probes("breast", min_frequency = 40)
  probes2 <- create_pancancer_probes("breast", min_frequency = 20)

  combined <- combine_probes(probes1, probes2)

  expect_s3_class(combined, "spatialCNV_probes")
  # Combined should have unique probe_ids
  expect_equal(length(unique(combined$probe_id)), nrow(combined))
})

test_that("create_patient_d_probes creates expected probes", {
  probes <- create_patient_d_probes()

  expect_s3_class(probes, "spatialCNV_probes")
  expect_equal(nrow(probes), 15)  # 6 GAIN + 9 LOSS probes

  # Check specific probes exist
  expect_true("11q13_gain" %in% probes$probe_id)
  expect_true("22q12_loss" %in% probes$probe_id)

  # Check event types
  expect_equal(sum(probes$event_type == "GAIN"), 6)
  expect_equal(sum(probes$event_type == "LOSS"), 9)
})

test_that("print.spatialCNV_probes works", {
  probes <- create_pancancer_probes("breast")

  # Should not error
  expect_output(print(probes), "spatialCNV Probe Set")
  expect_output(print(probes), "GAIN probes")
  expect_output(print(probes), "LOSS probes")
})

test_that("load_gene_coordinates parses tab-separated file", {
  # Create a temp file
  tmp_file <- tempfile(fileext = ".txt")
  writeLines(c(
    "GENE1\tchr1\t1000\t2000",
    "GENE2\tchr1\t3000\t4000",
    "GENE3\tchr2\t5000\t6000"
  ), tmp_file)

  coords <- load_gene_coordinates(tmp_file)

  expect_equal(nrow(coords), 3)
  expect_equal(names(coords), c("gene", "chr", "start", "end"))
  expect_equal(coords$gene, c("GENE1", "GENE2", "GENE3"))

  unlink(tmp_file)
})

test_that("map_genes_to_probes assigns genes correctly", {
  gene_coords <- data.frame(
    gene = c("CCND1", "RSF1", "BRAF", "TP53"),
    chr = c("chr11", "chr11", "chr7", "chr17"),
    start = c(69500000, 70000000, 140500000, 7500000),
    end = c(69600000, 70100000, 140600000, 7600000),
    stringsAsFactors = FALSE
  )

  probes <- create_patient_d_probes()
  probes_mapped <- map_genes_to_probes(gene_coords, probes)

  # Check genes were added
  expect_true("genes" %in% names(probes_mapped))
  expect_true("n_genes" %in% names(probes_mapped))

  # Check 11q13_gain got CCND1 and RSF1
  idx <- which(probes_mapped$probe_id == "11q13_gain")
  expect_true("CCND1" %in% probes_mapped$genes[[idx]])
  expect_true("RSF1" %in% probes_mapped$genes[[idx]])
})

test_that("get_probe_genes extracts gene list", {
  gene_coords <- data.frame(
    gene = c("CCND1", "RSF1"),
    chr = c("chr11", "chr11"),
    start = c(69500000, 70000000),
    end = c(69600000, 70100000),
    stringsAsFactors = FALSE
  )

  probes <- create_patient_d_probes(gene_coords)
  genes <- get_probe_genes(probes, "11q13_gain")

  expect_type(genes, "character")
  expect_true("CCND1" %in% genes)
})

test_that("filter_probes_by_genes removes low-gene probes", {
  gene_coords <- data.frame(
    gene = c("GENE1", "GENE2", "GENE3"),
    chr = rep("chr1", 3),
    start = c(150e6, 151e6, 152e6),
    end = c(150.1e6, 151.1e6, 152.1e6),
    stringsAsFactors = FALSE
  )

  probes <- create_patient_d_probes(gene_coords)
  filtered <- filter_probes_by_genes(probes, min_genes = 2)

  expect_true(all(filtered$n_genes >= 2))
})
