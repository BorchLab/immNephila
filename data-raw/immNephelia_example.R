## code to prepare `immNephelia_example` dataset goes here

immNephelia_example <- data.frame(
  TCR_alpha = c("CAVRIKESGNKLTF", "CASSLWTGSYNEQFF", "CASSLWTGSYNEQFF"),
  TCR_beta = c("CASSDSSGGYNEQFF", "CASSLWTGSYNEQFF", "CASSLWTGSYNEQFF"),
  HLA = c("HLA-A*02:01", "HLA-A*02:01", "HLA-B*07:02"),
  peptide = c("GILGFVFTL", "GILGFVFTL", "TPRVTGGGAM"),
  sample_id = c("sample1", "sample1", "sample2")
)

usethis::use_data(immNephelia_example, overwrite = TRUE)
