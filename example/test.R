library(tidyverse)

profile <- read_tsv("example/SchirmerM_2018.family_profile.tsv") |> 
  column_to_rownames("name")

sample_meta <- read_tsv("example/SchirmerM_2018.sample_meta.tsv")

align <- .align_profile_group(profile, sample_meta)
profile <- align$profile
sample_meta <- align$sample_meta

f <- "f__Bacteroidaceae"

df <- data.frame(
  group = sample_meta[["group"]],
  value = as.numeric(profile[f,])
)

calcu_pairwise_p(
  df, value ~ group, method = "wilcox", 
)

calcu_group_p(
  df, value ~ group, method = "kr", 
)

test_df <- calcu_pairwise_p_profile(
  profile, sample_meta, comparison = list(c("CD", "HC"), c("UC", "HC"))
)

test_df <- calcu_group_p_profile(
  profile, sample_meta, method = "kr"
)

test_df <- difference_analysis(
  profile, sample_meta, comparison = list(c("CD", "HC"), c("UC", "HC")), 
  method = "wilcox", input_scale = "raw", test_trans = "none", 
  fc_method = "arithmetic", fc_pseudo = 1e-6
)

profile <- read.delim("example/otu_table.tsv", row.names = 1)
taxonomy <- read.delim("example/taxon_meta.tsv")
taxonomy <- taxa_split(taxonomy)

x = profile_mpa(profile, taxonomy)


