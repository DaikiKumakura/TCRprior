test_that("chain aliases normalise and junk does not", {
  expect_equal(normalise_chain(c("TRB", "beta", "TCRB", " trb ")),
               rep("TRB", 4))
  expect_equal(normalise_chain(c("TRA", "alpha", "TCRA")), rep("TRA", 3))
  expect_true(all(is.na(normalise_chain(c("TRG", "TRD", "IGH", "", NA)))))
})

test_that("junction classification separates the failure modes", {
  expect_equal(classify_junction("CASSLGQETQYF"), "ok")
  expect_equal(classify_junction(""), "empty")
  expect_equal(classify_junction("CASS LGQETQYF"), "internal_whitespace")
  expect_equal(classify_junction("CASSLGQETQYX"), "bad_alphabet")
  expect_equal(classify_junction("CASSLGQ*TQYF"), "bad_alphabet")
  # a pure ACGT string is ambiguous, not silently translated
  expect_equal(classify_junction("ACGTACGTACGT"), "nucleotide_like")
  # ...but a short one made of those letters is a plausible peptide
  expect_equal(classify_junction("CAT"), "ok")
})

test_that("V-family mapping handles both nomenclatures and refuses to guess", {
  expect_equal(v_family_of("TRBV6-4*01")$v_family, "V06")
  expect_equal(v_family_of("TRBV7-9*01")$v_family, "V07")
  expect_equal(v_family_of("TRBV28*01")$v_family, "V28")
  # IEDB mixes the Adaptive spelling into the same column
  expect_equal(v_family_of("TCRBV6-5*01")$v_family, "V06")
  # several alleles of the same family are unambiguous
  expect_equal(v_family_of("TRBV30*01, TRBV30*02")$v_family, "V30")
  # genes from different families must stay unknown, not resolve to the first
  amb <- v_family_of("TRBV12-4*01, TRBV13-3*01")
  expect_equal(amb$status, "ambiguous")
  expect_true(is.na(amb$v_family))
  expect_equal(v_family_of(NA)$status, "missing")
  expect_equal(v_family_of("not a gene")$status, "unparsed")
})

test_that("HLA normalisation does not invent resolution", {
  expect_equal(normalise_hla("A*02:01")$allele, "HLA-A*02:01")
  expect_equal(normalise_hla("hla-a*02:01")$allele, "HLA-A*02:01")
  expect_equal(normalise_hla("DRB1*15:01")$locus, "DRB1")
  # low resolution stays low resolution
  low <- normalise_hla("A2")
  expect_equal(low$status, "low_resolution")
  expect_equal(normalise_hla("A*02")$status, "low_resolution")
  # an expression suffix is part of the allele, not noise to drop
  expect_equal(normalise_hla("A*02:01N")$allele, "HLA-A*02:01N")
  expect_equal(normalise_hla("rubbish")$status, "unparsed")
})
