# MR analysis of UKB-PPP ####
library(tidyverse)
library(TwoSampleMR)
library(data.table)

pqtl_iv_format <- format_data(
  dat = pqtl_iv, type = "exposure", snps = NULL, header = TRUE, min_pval = 1e-300,
  phenotype_col = "Protein", id_col = "OlinkID",
  snp_col = "SNP", chr_col = "chr.exposure", pos_col = "pos.exposure", 
  beta_col = "beta.exposure", se_col = "se.exposure", eaf_col = "eaf.exposure",pval_col = "pval.exposure",
  effect_allele_col = "effect_allele.exposure", other_allele_col = "other_allele.exposure", 
  samplesize_col = "samplesize.exposure"
)

out_summary <- fread("./GCST90132223_hg38_RA.txt", data.table = FALSE)
out_summary <- out_summary %>% 
  select(1,2,3,4,5,6,7,8,9,10) %>% 
  set_names('SNP','chr.outcome','pos.outcome','effect_allele.outcome','other_allele.outcome','eaf.outcome',
            'beta.outcome','se.outcome','pval.outcome','samplesize.outcome') %>% 
  mutate(outcome = "RA",id.outcome = 'GCST90132223') %>% 
  filter(chr.outcome %in% c(1:22))

out <- out_summary %>% 
  filter(SNP %in% pqtl_iv_format$SNP)

## proxy ####
out_proxy <- MR_proxy(exp = pqtl_iv_format, out = out, out_summary = out_summary,
                      ld_token = "Your_Token")

## harmonise ####
dat <- harmonise_data(exposure_dat = pqtl_iv_format, outcome_dat = out_proxy)

dat_correct <- dat_correct %>%
  filter(pval.outcome > 5e-08)

protein_cohort <- read_csv("./Cohort/protein_cohort_314.csv") %>%
  pull(Assay)

## Sensitivity analysis ####
res_hetergeneity <- mr_heterogeneity(dat = dat_correct, method_list=c("mr_ivw"))
res_pleiotropy <- mr_pleiotropy_test(dat = dat_correct)

res_het_ple <- res_hetergeneity %>% 
  left_join(res_pleiotropy %>% 
              select(-se,-outcome, -exposure,-id.outcome),
            by = "id.exposure")

res_het_ple.2 <- res_het_ple %>% 
  filter(exposure %in% protein_cohort)

protein_with_het <- res_hetergeneity %>% 
  filter(Q_pval < 0.05) %>% 
  pull(exposure)

protein_without_het <- res_hetergeneity %>% 
  filter(Q_pval > 0.05) %>% 
  pull(exposure)

res <- mr(dat = dat_correct, 
          method_list = c("mr_wald_ratio","mr_ivw","mr_ivw_fe","mr_egger_regression"))
res <- generate_odds_ratios(mr_res = res) %>% 
  mutate(
    or_ci = sprintf("%.2f (%.2f, %.2f)",
                    or, or_lci95, or_uci95)
  )

res_final <- res %>% 
  filter(!method == "MR Egger") %>%
  mutate(
    method_keep = case_when(
      method == "Wald ratio" ~ TRUE,
      (method == "Inverse variance weighted" & exposure %in% protein_with_het) ~ TRUE,
      (method == "Inverse variance weighted (fixed effects)" & exposure %in% protein_without_het) ~ TRUE,
      TRUE ~ FALSE
    )
  ) %>% 
  filter(method_keep == TRUE) %>% 
  filter(exposure %in% protein_cohort) %>%
  mutate(pval.adj = p.adjust(pval, method = "BH")) %>% 
  select(-method_keep)

res_steiger <- directionality_test(dat = dat_correct)
res_steiger_filter <- steiger_filtering(dat = dat_correct)

# Colocalization analysis ####
library(tidyverse)
library(data.table)
library(coloc)
library(locuscomparer)

gwas <- fread("./GCST90132223_hg38_RA.txt", data.table = F)

pqtl_info <- pqtl_info %>% 
  select(Assay, UniProt, OlinkID, Panel, HGNC.symbol, ensembl_id, chr, gene_start, gene_end) %>% 
  mutate(gene_length = gene_end - gene_start,
         gene_center = (gene_start + gene_end)/2)

coloc_res <-  as.data.frame(matrix(NA, ncol = 13, nrow = length(olinkid)))
colnames(coloc_res) <- c("OlinkID", "Assay", "Symbol", "Lead_SNP","SNP.PP.H4", "P.pQTL", "P.GWAS", 
                         "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf","PP.H4.abf", "nsnps")
count <- 0
disease_name <- "RA"
range <- 1000000 

for (i in seq_along(olinkid)) {
  cat(paste0("\n--- Loop num: ",count+i," out of ",length(olinkid),": ",olinkid[i], " ---\n"))
  
  olinkid_current <- toupper(olinkid[i])
  protein_name <- pqtl_info %>% filter(OlinkID == olinkid_current) %>% pull(Assay)
  
  symbol <- pqtl_info %>% filter(OlinkID == olinkid_current) %>% 
    distinct(OlinkID, .keep_all = TRUE) %>% 
    pull(HGNC.symbol)
  
  CHR <- pqtl_info %>% filter(OlinkID == olinkid_current) %>% 
    distinct(OlinkID, .keep_all = TRUE) %>% 
    pull(chr)
  
  POS <- pqtl_info %>% filter(OlinkID == olinkid_current) %>% 
    distinct(OlinkID, .keep_all = TRUE) %>% 
    pull(gene_center)
  
  pqtl_file <- pqtl_files[str_detect(pqtl_files, fixed(olinkid[i]))]
  
  if (length(pqtl_file) == 0) {
    warning(paste("pQTL file not found for OlinkID:", olinkid_current, ". Skipping this protein."))
    
    coloc_res$OlinkID[i] <- olinkid_current
    coloc_res$Assay[i] <- protein_name
    coloc_res$Symbol[i] <- symbol
    coloc_res$Lead_SNP[i] <- NA
    coloc_res$SNP.PP.H4[i] <- NA
    coloc_res$P.pQTL[i] <- NA
    coloc_res$P.GWAS[i] <- NA
    coloc_res$nsnps[i] <- NA
    coloc_res$PP.H0.abf[i] <- NA
    coloc_res$PP.H1.abf[i] <- NA
    coloc_res$PP.H2.abf[i] <- NA
    coloc_res$PP.H3.abf[i] <- NA
    coloc_res$PP.H4.abf[i] <- NA
    
    next
  }
  
  pqtl_path <- file.path(pqtl_folder, pqtl_file)
  
  pqtl <- fread(pqtl_path, data.table = FALSE)
  
  n_pqtl <- max(pqtl$N)
  
  pqtl_c <- pqtl %>% 
    select(rsid, CHROM, GENPOS, ALLELE1, ALLELE0, A1FREQ, N, BETA, SE, P_VALUE) %>% 
    filter(CHROM == CHR & GENPOS > POS - range & GENPOS < POS + range) %>% 
    mutate(MAF = if_else(A1FREQ > 0.5, 1 - A1FREQ, A1FREQ)) %>%
    mutate(P_VALUE = if_else(P_VALUE == 0, 1e-300, P_VALUE)) %>% 
    mutate(VAR = SE^2)
  
  gwas_c <- gwas %>% 
    filter(chr == CHR & bp > POS - range & bp < POS + range) %>% 
    mutate(maf = if_else(eaf > 0.5, 1 - eaf, eaf),
           maf = if_else(maf == 0, 0.001, maf)) %>%
    mutate(p = if_else(p == 0, 1e-300, p)) %>% 
    mutate(var = se^2)
  
  sameSNP <- intersect(gwas_c$SNP,pqtl_c$rsid)
  
  gwas_c <- gwas_c %>%
    filter(SNP %in% sameSNP) %>%
    select(SNP, beta, var, eaf, maf, p, ea, oa)
  pqtl_c <- pqtl_c %>%
    filter(rsid %in% sameSNP) %>%
    select(rsid, BETA, VAR, A1FREQ, MAF, P_VALUE, ALLELE1, ALLELE0)
  
  dat_aligned <- gwas_c %>%
    inner_join(pqtl_c, by = c("SNP" = "rsid")) %>% 
    mutate(
      alleles_match =
        (ea == ALLELE1 & oa == ALLELE0) |
        (ea == ALLELE0 & oa == ALLELE1),
      flip = ea == ALLELE0 & oa == ALLELE1
    ) %>%
    filter(alleles_match) %>%
    mutate(
      beta_gwas_aligned = if_else(flip, -beta, beta),
      var_gwas_aligned  = var,  # 方差不变
      beta_pqtl_aligned = BETA,
      var_pqtl_aligned  = VAR
    ) %>% 
    distinct(SNP, .keep_all = TRUE)
  
  result <- coloc.abf(dataset1=list(snp = dat_aligned$SNP,
                                    beta = dat_aligned$beta_gwas_aligned,
                                    varbeta = dat_aligned$var_gwas_aligned,
                                    type = "cc", 
                                    pvalues = dat_aligned$p
  ),
  dataset2=list(snp = dat_aligned$SNP,
                beta = dat_aligned$beta_pqtl_aligned,
                varbeta = dat_aligned$var_pqtl_aligned,
                type = "quant", 
                pvalues = dat_aligned$P_VALUE,
                sdY = 1
  ),
  MAF = dat_aligned$A1FREQ,
  p1 = 1e-04, p2 = 1e-04, p12 = 1e-05)
  
  lead_SNP <- result$results$snp[which.max(result$results$SNP.PP.H4)]
  
  coloc_res$OlinkID[i] <- olinkid_current
  coloc_res$Assay[i] <- protein_name
  coloc_res$Symbol[i] <- symbol
  coloc_res$Lead_SNP[i] <- lead_SNP
  coloc_res$SNP.PP.H4[i] <- max(result$results$SNP.PP.H4)
  coloc_res$P.pQTL[i] <- pqtl_c %>% filter(rsid == lead_SNP) %>% pull(P_VALUE)
  coloc_res$P.GWAS[i] <- gwas_c %>% filter(SNP == lead_SNP) %>% pull(p)
  coloc_res$nsnps[i] <- result$summary[1]
  coloc_res$PP.H0.abf[i] <- result$summary[2]
  coloc_res$PP.H1.abf[i] <- result$summary[3]
  coloc_res$PP.H2.abf[i] <- result$summary[4]
  coloc_res$PP.H3.abf[i] <- result$summary[5]
  coloc_res$PP.H4.abf[i] <- result$summary[6]
  
}

