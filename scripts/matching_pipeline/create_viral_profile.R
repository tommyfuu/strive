library(tidyverse)



pseudo_matches <- tibble(
  qseqid   = c(
    rep("new_prot1", 3),
    rep("new_prot2", 3),
    rep("new_prot3", 3)
  ),
  sseqid   = c(
    "MGV-GENOME-0329325_33", "MGV-GENOME-0332866_17",  "MGV-GENOME-0328101_32",  "MGV-GENOME-4428942_17", 
    "MGV-GENOME-0363650_33",  "MGV-GENOME-0276673_39",  "MGV-GENOME-4429729_32",  "MGV-GENOME-0326504_14", 
    "MGV-GENOME-0331094_20"  
  ),
  representative = "MGV-GENOME-0209656_32",
  pident    = c(98.5, 75.2, 82.3,  90.1, 90.1, 88.7,  60.4, 60.4, 99.9),
  length    = c(210, 210, 210,  150, 150, 150,  320, 320, 320),
  mismatch  = length - round(length * pident/100),
  gapopen   = sample(0:2, 9, TRUE),
  qstart    = rep(1, 9),
  qend      = rep(c(210, 150, 320), each = 3),
  sstart    = rep(1, 9),
  send      = rep(c(210, 150, 320), each = 3),
  evalue    = c(1e-50, 1e-10, 1e-20,   1e-5, 1e-6, 1e-4,   1e-2, 1e-3, 1e-100),
  bitscore  = c(500, 200, 300,  250, 260, 240,  100, 110, 600)
)


# Choose best hit per query.
#    Here we pick by highest percent identity; tie‐break by bit‐score.
best_by_pident <- pseudo_matches %>%
  group_by(qseqid) %>%
  arrange(desc(pident), desc(bitscore)) %>%
  slice_head(n = 1) %>%
  ungroup()

best_by_pident[,1:3]



presence_absence_matrix <- read.csv("complete_alphafold_pipeline/presence_absence_matrix_new.csv")



new_profile <- best_by_pident %>%
  distinct(representative) %>%         
  mutate(presence = 1L) %>%
  pivot_wider(
    names_from  = representative,
    values_from = presence,
    values_fill = 0L
  ) %>%
  mutate(virus_id = "new_virus_001") %>%
  select(virus_id, everything())

# 4. Make the new_profile has exactly the same columns
all_cols <- colnames(presence_absence_matrix_check)
new_profile <- new_profile %>%
  add_column(!!!setdiff(all_cols, colnames(new_profile)) %>% 
               map(~0L) %>% 
               set_names(setdiff(all_cols, colnames(new_profile)))) %>%
  select(all_of(all_cols))



