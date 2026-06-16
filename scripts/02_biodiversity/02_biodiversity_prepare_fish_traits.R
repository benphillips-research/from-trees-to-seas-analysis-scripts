# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 02_biodiversity_prepare_fish_traits.R
# Stage: Biodiversity workflow
#
# Purpose:
#   Adds fish trait/group classifications used for fish biodiversity response variables.
#
# Main inputs:
#   Fish taxa metadata, fish count data and external trait/designation lookup files.
#
# Main outputs:
#   Fish taxa trait lookup and augmented fish metadata files.
#
# Notes:
#   Run after 01_biodiversity_prepare_records.R and before the main biodiversity analysis.
#
# The scripts in this repository reflect the analysis workflow used for the
# report. They are provided for transparency, interpretation and follow-up
# research. They are not packaged software; users may need to update local paths
# and obtain source datasets from the providers listed in the report.
# ==============================================================================

if (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(readr)
  library(stringr)
  library(rfishbase)
  library(tibble)
  library(sf)
})

options(warnPartialMatchArgs = TRUE)

wd.main     <- "C:/Users/benph/Desktop/GIS/OFL_outputs/"
wd.gis      <- "C:/Users/benph/Desktop/GIS/"
taxa_file   <- file.path(wd.main, "2_A_bdiv_fish_meta_taxa.csv")
lookup_csv  <- file.path(wd.main, "2_0_fish_traits_lookup.csv")
out_aug_csv <- file.path(wd.main, "2_A_bdiv_fish_meta_taxa_traits.csv")
fish_counts_file <- file.path(wd.main, "2_A_bdiv_fish.csv")
fish_meta_gpkg   <- file.path(wd.main, "2_A_bdiv_fish_meta.gpkg")
fish_meta_layer  <- "2_A_bdiv_fish_meta"

jncc_xlsx   <- file.path(wd.gis, "Taxon-designations.xlsx")
feas_xlsx   <- file.path(wd.gis, "FEAS_database.xlsx")

report_dir  <- file.path(wd.main, "reports")

eufg_fullname <- function(code) {
  dplyr::case_when(
    is.na(code) ~ NA_character_,
    code == "FS"    ~ "Freshwater straggler",
    code == "FM"    ~ "Freshwater migrant",
    code == "ES"    ~ "Estuarine resident",
    code == "MM"    ~ "Marine migrant",
    code == "MS"    ~ "Marine straggler",
    code == "DI"    ~ "Diadromous",
    code == "DI-AN" ~ "Diadromous (anadromous)",
    code == "DI-CA" ~ "Diadromous (catadromous)",
    code == "DI-AM" ~ "Diadromous (amphidromous)",
    TRUE ~ NA_character_
  )
}

clean_latin <- function(x) {
  x <- str_squish(as.character(x))
  x <- str_replace_all(x, "\\s+", " ")
  x <- str_replace(x, "\\s+sp\\.?$", "")
  x <- str_replace(x, "\\s+spp\\.?$", "")
  x
}

is_binomial <- function(x) {
  x <- clean_latin(x)
  !is.na(x) & x != "" &
    str_count(x, " ") == 1 &
    !str_detect(x, " x ") &
    !str_detect(x, "idae$")
}

get_rank <- function(x) {
  x <- clean_latin(x)
  dplyr::case_when(
    is.na(x) | x == "" ~ "unknown",
    str_detect(x, "idae$") ~ "family",
    str_count(x, " ") == 0 ~ "genus",
    TRUE ~ "species"
  )
}

get_genus <- function(x) {
  x <- clean_latin(x)
  ifelse(is.na(x) | x == "", NA_character_, str_split(x, " ", simplify = TRUE)[,1])
}

clean_feas_eufg <- function(x) {
  x0 <- str_to_upper(str_squish(as.character(x)))
  x0 <- str_replace_all(x0, "^\\(|\\)$", "")
  x0 <- str_replace_all(x0, "\\(.*?\\)", "")
  x0 <- str_squish(x0)
  x0 <- str_replace(x0, "\\s+.*$", "")
  ifelse(is.na(x0) | x0 == "", NA_character_, x0)
}

mode_with_threshold <- function(x, min_n = 2, min_share = 0.6) {
  x <- x[!is.na(x) & x != ""]
  if (length(x) < min_n) return(NA_character_)
  tab <- sort(table(x), decreasing = TRUE)
  top <- names(tab)[1]
  top_n <- as.integer(tab[1])
  if (length(tab) > 1 && top_n == as.integer(tab[2])) return(NA_character_)
  if (top_n / length(x) < min_share) return(NA_character_)
  top
}

norm_iucn <- function(x) {
  x0 <- str_to_upper(str_squish(as.character(x)))
  code <- str_extract(x0, "(RE|CR|EN|VU|NT|LC|DD|NE)")
  code <- case_when(
    str_detect(x0, "CRITICALLY\\s+ENDANGERED") ~ "CR",
    str_detect(x0, "(^|\\W)ENDANGERED(\\W|$)") ~ "EN",
    str_detect(x0, "VULNERABLE") ~ "VU",
    str_detect(x0, "NEAR\\s+THREATENED") ~ "NT",
    str_detect(x0, "LEAST\\s+CONCERN") ~ "LC",
    str_detect(x0, "DATA\\s+DEFICIENT") ~ "DD",
    str_detect(x0, "NOT\\s+EVALUATED") ~ "NE",
    TRUE ~ code
  )
  case_when(
    code %in% c("DD", "NE") ~ NA_character_,
    TRUE ~ code
  )
}

commercial_map <- function(x) {
  x0 <- stringr::str_to_lower(stringr::str_squish(as.character(x)))
  cls <- dplyr::case_when(
    is.na(x0) | x0 == "" ~ "Unknown",
    x0 %in% c("of no interest", "no interest", "not of interest") ~ "None",
    stringr::str_detect(x0, "no\\s+interest") ~ "None",
    stringr::str_detect(x0, "not\\s+of\\s+interest") ~ "None",
    x0 %in% c("non-commercial", "non commercial") ~ "None",
    x0 == "highly commercial" ~ "High",
    x0 == "commercial" ~ "Medium",
    x0 %in% c("minor commercial", "subsistence fisheries", "subsistence") ~ "Low",
    TRUE ~ "Unknown"
  )
  score <- dplyr::case_when(
    cls == "High" ~ 3L,
    cls == "Medium" ~ 2L,
    cls == "Low" ~ 1L,
    cls == "None" ~ 0L,
    TRUE ~ NA_integer_
  )
  tibble::tibble(Commercial_class = cls, Commercial_score = score)
}

taxa_all <- readr::read_csv(taxa_file, show_col_types = FALSE) %>%
  transmute(
    SPECIES_ID   = as.character(SPECIES_ID),
    TAXON_NAME = as.character(TAXON_NAME),
    LATIN_NAME   = clean_latin(as.character(LATIN_NAME))
  ) %>%
  distinct()

feas_raw <- readxl::read_excel(feas_xlsx, sheet = "FEAS")

feas_species <- feas_raw %>%
  transmute(
    LATIN_NAME = clean_latin(as.character(Species)),
    Family = clean_latin(as.character(Family)),
    FEAS = suppressWarnings(as.numeric(FEAS)),
    SE   = suppressWarnings(as.numeric(SE)),
    EUFG_raw  = str_squish(as.character(EUFG)),
    EUFG_proc = clean_feas_eufg(EUFG_raw),
    Genus = get_genus(Species)
  ) %>%
  filter(!is.na(LATIN_NAME), LATIN_NAME != "") %>%
  group_by(LATIN_NAME) %>%
  summarise(
    Family = dplyr::first(na.omit(Family)),
    Genus  = dplyr::first(na.omit(Genus)),
    FEAS   = if (all(is.na(FEAS))) NA_real_ else mean(FEAS, na.rm = TRUE),
    SE     = if (all(is.na(SE)))   NA_real_ else mean(SE, na.rm = TRUE),
    EUFG_raw  = dplyr::first(na.omit(EUFG_raw)),
    EUFG_proc = dplyr::first(na.omit(EUFG_proc)),
    .groups = "drop"
  ) %>%
  mutate(
    EUFG_full = eufg_fullname(EUFG_proc)
  )

genus_stats <- feas_species %>%
  filter(!is.na(Genus), Genus != "") %>%
  group_by(Genus) %>%
  summarise(
    n_genus = n(),
    FEAS_genus = if (sum(!is.na(FEAS)) >= 2) mean(FEAS, na.rm = TRUE) else NA_real_,
    SE_genus   = if (sum(!is.na(SE))   >= 2) mean(SE, na.rm = TRUE)   else NA_real_,
    EUFG_genus = mode_with_threshold(EUFG_proc, min_n = 2, min_share = 0.6),
    .groups = "drop"
  ) %>%
  mutate(EUFG_full_genus = eufg_fullname(EUFG_genus))

family_stats <- feas_species %>%
  filter(!is.na(Family), Family != "") %>%
  group_by(Family) %>%
  summarise(
    n_family = n(),
    FEAS_family = if (sum(!is.na(FEAS)) >= 3) mean(FEAS, na.rm = TRUE) else NA_real_,
    SE_family   = if (sum(!is.na(SE))   >= 3) mean(SE, na.rm = TRUE)   else NA_real_,
    EUFG_family = mode_with_threshold(EUFG_proc, min_n = 3, min_share = 0.6),
    .groups = "drop"
  ) %>%
  mutate(EUFG_full_family = eufg_fullname(EUFG_family))

jncc <- readxl::read_excel(
  jncc_xlsx,
  sheet = "Summary for each taxon",
  skip = 4
)

jncc_lookup <- jncc %>%
  transmute(
    LATIN_NAME = clean_latin(as.character(Recommended_taxon_name)),
    IUCN_global_raw = as.character(`F: Global Red list status`),
    OSPAR  = as.character(`C2: OSPAR`),
    UK_BAP = as.character(`Ha: Biodiversity Action Plan UK list of priority species`),
    ENG    = as.character(`Hb: Biodiversity Lists - England`),
    SCO    = as.character(`Hc: Biodiversity Lists - Scotland`),
    WAL    = as.character(`Hd: Biodiversity Lists - Wales`),
    NI     = as.character(`He: Biodiversity Lists - Northern Ireland`)
  ) %>%
  filter(!is.na(LATIN_NAME), LATIN_NAME != "") %>%
  distinct(LATIN_NAME, .keep_all = TRUE)

latin_species <- unique(taxa_all$LATIN_NAME[is_binomial(taxa_all$LATIN_NAME)])

validated <- rfishbase::validate_names(latin_species)

name_xwalk <- if (is.data.frame(validated)) {
  validated %>%
    transmute(
      LATIN_NAME  = clean_latin(as.character(LATIN_NAME)),
      FB_SCI_NAME = clean_latin(as.character(FB_SCI_NAME))
    )
} else if (is.character(validated) && length(validated) == length(latin_species)) {
  tibble(LATIN_NAME = latin_species, FB_SCI_NAME = as.character(validated))
} else {
  tibble(LATIN_NAME = latin_species, FB_SCI_NAME = NA_character_)
} %>%
  filter(!is.na(LATIN_NAME), LATIN_NAME != "") %>%
  distinct(LATIN_NAME, .keep_all = TRUE)

fb_df <- tryCatch(
  as_tibble(rfishbase::species(unique(na.omit(name_xwalk$FB_SCI_NAME)))),
  error = function(e) tibble()
)

imp_col <- intersect(names(fb_df), c("Importance", "importance"))[1]
sci_col <- intersect(names(fb_df), c("Species", "SpecName", "SciName", "scientific_name"))[1]
fw_col  <- intersect(names(fb_df), c("Freshwater", "freshwater"))[1]
br_col  <- intersect(names(fb_df), c("Brackish", "brackish"))[1]
sw_col  <- intersect(names(fb_df), c("Saltwater", "saltwater", "Marine", "marine"))[1]
mg_col  <- intersect(names(fb_df), c("Migrate", "migrate", "Migratory", "migratory"))[1]

fb_traits <- if (nrow(fb_df) > 0 && !is.na(imp_col) && !is.na(sci_col)) {
  fb_df %>%
    transmute(
      FB_SCI_NAME = clean_latin(as.character(.data[[sci_col]])),
      Commercial_raw = as.character(.data[[imp_col]]),
      Freshwater = if (!is.na(fw_col)) suppressWarnings(as.integer(.data[[fw_col]])) else NA_integer_,
      Brackish   = if (!is.na(br_col)) suppressWarnings(as.integer(.data[[br_col]])) else NA_integer_,
      Saltwater  = if (!is.na(sw_col)) suppressWarnings(as.integer(.data[[sw_col]])) else NA_integer_,
      Migrate    = if (!is.na(mg_col)) suppressWarnings(as.integer(.data[[mg_col]])) else NA_integer_
    ) %>%
    left_join(name_xwalk, by = "FB_SCI_NAME") %>%
    distinct(LATIN_NAME, .keep_all = TRUE)
} else {
  tibble(LATIN_NAME = latin_species, Commercial_raw = NA_character_,
         Freshwater = NA_integer_, Brackish = NA_integer_, Saltwater = NA_integer_, Migrate = NA_integer_)
}

fb_eufg_infer <- function(Freshwater, Brackish, Saltwater, Migrate) {
  if (!is.na(Migrate) && Migrate == 1L) return("DI")
  fw <- !is.na(Freshwater) && Freshwater == 1L
  br <- !is.na(Brackish)   && Brackish   == 1L
  sw <- !is.na(Saltwater)  && Saltwater  == 1L
  if (fw && !sw && !br) return("FM")
  if (br && !sw && fw)  return("ES")
  if (sw && br && !fw)  return("MM")
  if (sw && !br && !fw) return("MS")
  NA_character_
}

traits_base <- taxa_all %>%
  distinct(LATIN_NAME) %>%
  mutate(
    Rank = get_rank(LATIN_NAME),
    Genus = get_genus(LATIN_NAME)
  ) %>%
  left_join(feas_species %>% select(LATIN_NAME, Family, FEAS, SE, EUFG_raw, EUFG_proc, EUFG_full), by = "LATIN_NAME") %>%
  mutate(
    Trait_source = ifelse(!is.na(EUFG_proc) | !is.na(FEAS) | !is.na(SE), "FEAS_species", NA_character_),
    Trait_confidence = ifelse(!is.na(Trait_source), "High", NA_character_)
  )

traits_genus_fill <- traits_base %>%
  left_join(genus_stats, by = "Genus") %>%
  mutate(
    FEAS = ifelse(is.na(FEAS) & Rank %in% c("species","genus") & !is.na(FEAS_genus), FEAS_genus, FEAS),
    SE   = ifelse(is.na(SE)   & Rank %in% c("species","genus") & !is.na(SE_genus),   SE_genus,   SE),
    EUFG_proc = ifelse(is.na(EUFG_proc) & Rank %in% c("species","genus") & !is.na(EUFG_genus), EUFG_genus, EUFG_proc),
    EUFG_full = ifelse(is.na(EUFG_full) & !is.na(EUFG_proc), eufg_fullname(EUFG_proc), EUFG_full),
    EUFG_raw  = ifelse(is.na(EUFG_raw)  & !is.na(EUFG_proc), EUFG_proc, EUFG_raw),
    Trait_source = ifelse(is.na(Trait_source) & (!is.na(EUFG_genus) | !is.na(FEAS_genus) | !is.na(SE_genus)) & Rank %in% c("species","genus"),
                          "Genus_inferred", Trait_source),
    Trait_confidence = ifelse(Trait_source == "Genus_inferred", "Medium", Trait_confidence)
  ) %>%
  select(-n_genus, -FEAS_genus, -SE_genus, -EUFG_genus, -EUFG_full_genus)

traits_family_fill <- traits_genus_fill %>%
  left_join(family_stats, by = "Family") %>%
  mutate(
    FEAS = ifelse(is.na(FEAS) & Rank %in% c("species","genus","family") & !is.na(FEAS_family), FEAS_family, FEAS),
    SE   = ifelse(is.na(SE)   & Rank %in% c("species","genus","family") & !is.na(SE_family),   SE_family,   SE),
    EUFG_proc = ifelse(is.na(EUFG_proc) & Rank %in% c("species","genus","family") & !is.na(EUFG_family), EUFG_family, EUFG_proc),
    EUFG_full = ifelse(is.na(EUFG_full) & !is.na(EUFG_proc), eufg_fullname(EUFG_proc), EUFG_full),
    EUFG_raw  = ifelse(is.na(EUFG_raw)  & !is.na(EUFG_proc), EUFG_proc, EUFG_raw),
    Trait_source = ifelse(is.na(Trait_source) & (!is.na(EUFG_family) | !is.na(FEAS_family) | !is.na(SE_family)) & Rank %in% c("species","genus","family"),
                          "Family_inferred", Trait_source),
    Trait_confidence = ifelse(Trait_source == "Family_inferred", "Low", Trait_confidence)
  ) %>%
  select(-n_family, -FEAS_family, -SE_family, -EUFG_family, -EUFG_full_family)

traits_fb_fill <- traits_family_fill %>%
  left_join(fb_traits %>% select(LATIN_NAME, Commercial_raw, Freshwater, Brackish, Saltwater, Migrate), by = "LATIN_NAME") %>%
  mutate(
    EUFG_proc_fb = mapply(fb_eufg_infer, Freshwater, Brackish, Saltwater, Migrate),
    EUFG_proc = ifelse(is.na(EUFG_proc) & Rank == "species" & !is.na(EUFG_proc_fb), EUFG_proc_fb, EUFG_proc),
    EUFG_full = ifelse(is.na(EUFG_full) & !is.na(EUFG_proc), eufg_fullname(EUFG_proc), EUFG_full),
    EUFG_raw  = ifelse(is.na(EUFG_raw)  & !is.na(EUFG_proc), EUFG_proc, EUFG_raw),
    Trait_source = ifelse(is.na(Trait_source) & !is.na(EUFG_proc_fb) & Rank == "species", "FishBase_inferred", Trait_source),
    Trait_confidence = ifelse(Trait_source == "FishBase_inferred", "Low", Trait_confidence)
  ) %>%
  select(-EUFG_proc_fb, -Freshwater, -Brackish, -Saltwater, -Migrate)

traits_enriched <- traits_fb_fill %>%
  left_join(jncc_lookup, by = "LATIN_NAME") %>%
  mutate(
    IUCN_global = norm_iucn(IUCN_global_raw),
    IUCN_global_score = case_when(
      IUCN_global == "CR" ~ 5L,
      IUCN_global == "EN" ~ 4L,
      IUCN_global == "VU" ~ 3L,
      IUCN_global == "NT" ~ 2L,
      IUCN_global == "LC" ~ 1L,
      TRUE ~ NA_integer_
    ),
    IUCN_global_threat = ifelse(!is.na(IUCN_global), IUCN_global %in% c("VU", "EN", "CR"), NA),
    OSPAR_flag  = !is.na(OSPAR)  & OSPAR  != "",
    UKBAP_flag  = !is.na(UK_BAP) & UK_BAP != "",
    Country_flag = (!is.na(ENG) & ENG != "") |
      (!is.na(SCO) & SCO != "") |
      (!is.na(WAL) & WAL != "") |
      (!is.na(NI)  & NI  != ""),
    UK_concern = OSPAR_flag | UKBAP_flag | Country_flag,
    UK_concern_flag = ifelse(UK_concern, "Y", "N"),
    UK_concern_source = case_when(
      OSPAR_flag ~ "OSPAR",
      UKBAP_flag ~ "UKBAP",
      Country_flag ~ "CountryList",
      TRUE ~ "None"
    )
  ) %>%
  bind_cols(commercial_map(.$Commercial_raw)) %>%
  mutate(
    Commercial_flag = case_when(
      Commercial_class %in% c("High", "Medium", "Low") ~ "Y",
      Commercial_class == "None" ~ "N",
      TRUE ~ "U"
    )
  )

traits_by_latin <- traits_enriched %>%
  select(
    LATIN_NAME,
    FEAS, SE,
    EUFG_raw, EUFG_proc, EUFG_full,
    Trait_source, Trait_confidence,
    UK_concern_flag, UK_concern_source,
    IUCN_global, IUCN_global_threat, IUCN_global_score,
    Commercial_flag, Commercial_class, Commercial_score, Commercial_raw
  )

fish_meta_taxa_traits <- taxa_all %>%
  left_join(traits_by_latin, by = "LATIN_NAME", relationship = "many-to-one")

if (nrow(fish_meta_taxa_traits) != nrow(taxa_all)) {
  stop("Row count changed after joining traits: check LATIN_NAME duplicates / join keys.")
}

n_dup <- taxa_all %>%
  filter(!is.na(LATIN_NAME), LATIN_NAME != "") %>%
  count(LATIN_NAME) %>%
  filter(n > 1) %>%
  nrow()

if (n_dup > 0) {
  message("Note: input taxa contains duplicated LATIN_NAME values; traits were joined many-to-one safely.")
}

missing_feas <- traits_by_latin %>%
  filter(is.na(FEAS) & is.na(SE) & is.na(EUFG_raw)) %>%
  distinct(LATIN_NAME) %>%
  arrange(LATIN_NAME)

if (nrow(missing_feas) > 0) {
  message("Taxa with no FEAS/SE/EUFG after all inference steps (showing up to 50):")
  print(missing_feas, n = min(50, nrow(missing_feas)))
}

readr::write_csv(traits_by_latin, lookup_csv)
readr::write_csv(fish_meta_taxa_traits, out_aug_csv)

message("Lookup written to:")
message(lookup_csv)
message("Augmented fish taxa traits table written to:")
message(out_aug_csv)

############################################
######## FISH META RICHNESS SUMMARIES ######
############################################

fish_counts <- readr::read_csv(fish_counts_file, show_col_types = FALSE) %>%
  transmute(
    SAMPLE_ID  = as.character(SAMPLE_ID),
    TAXON_NAME = stringr::str_squish(as.character(TAXON_NAME)),
    COUNT      = suppressWarnings(as.numeric(COUNT))
  )

fish_meta <- sf::st_read(fish_meta_gpkg, layer = fish_meta_layer, quiet = TRUE) %>%
  mutate(
    SAMPLE_ID = as.character(SAMPLE_ID)
  )

# Use the traits table you already created in this script
traits_for_join <- fish_meta_taxa_traits %>%
  transmute(
    TAXON_NAME        = stringr::str_squish(as.character(TAXON_NAME)),
    UK_concern_flag   = as.character(UK_concern_flag),
    Commercial_score  = suppressWarnings(as.numeric(Commercial_score)),
    EUFG_proc         = stringr::str_squish(as.character(EUFG_proc))
  ) %>%
  distinct(TAXON_NAME, .keep_all = TRUE)

fish_counts_traits <- fish_counts %>%
  left_join(traits_for_join, by = "TAXON_NAME") %>%
  mutate(
    present = !is.na(COUNT) & COUNT > 0
  )

# Presence/absence species table per sample
fish_pa <- fish_counts_traits %>%
  filter(present) %>%
  distinct(SAMPLE_ID, TAXON_NAME, .keep_all = TRUE)

# Calculate requested richness measures
richness_by_sample <- fish_pa %>%
  group_by(SAMPLE_ID) %>%
  summarise(
    SPP_RICH_UKconcern = n_distinct(TAXON_NAME[UK_concern_flag == "Y"]),
    SPP_RICH_commercial = n_distinct(TAXON_NAME[!is.na(Commercial_score) & Commercial_score >= 2]),
    SPP_RICH_estuary_resident = n_distinct(TAXON_NAME[EUFG_proc == "ES"]),
    SPP_RICH_migratory_estuary = n_distinct(TAXON_NAME[
      EUFG_proc %in% c("FM", "DI", "DI-AN", "DI-CA", "DI-AM")
    ]),
    .groups = "drop"
  )

# Join to fish meta
fish_meta_out <- fish_meta %>%
  left_join(richness_by_sample, by = c("SAMPLE_ID" = "SAMPLE_ID")) %>%
  mutate(
    SPP_RICH_UKconcern = ifelse(is.na(SPP_RICH_UKconcern), 0L, as.integer(SPP_RICH_UKconcern)),
    SPP_RICH_commercial = ifelse(is.na(SPP_RICH_commercial), 0L, as.integer(SPP_RICH_commercial)),
    SPP_RICH_estuary_resident = ifelse(is.na(SPP_RICH_estuary_resident), 0L, as.integer(SPP_RICH_estuary_resident)),
    SPP_RICH_migratory_estuary = ifelse(is.na(SPP_RICH_migratory_estuary), 0L, as.integer(SPP_RICH_migratory_estuary))
  )

# Safety checks
n_overlap_ids <- length(intersect(unique(fish_counts$SAMPLE_ID), unique(fish_meta$SAMPLE_ID)))
message("Fish SAMPLE_ID / meta SAMPLE_ID overlap: ", n_overlap_ids)

unmatched_taxa_richness <- fish_counts_traits %>%
  filter(is.na(UK_concern_flag) & is.na(Commercial_score) & is.na(EUFG_proc)) %>%
  distinct(TAXON_NAME)

message("Unmatched fish taxa in richness join: ", nrow(unmatched_taxa_richness))

if (nrow(fish_meta_out) != nrow(fish_meta)) {
  stop("Row count changed after joining richness metrics to fish meta.")
}

# Overwrite the original GPKG
if (file.exists(fish_meta_gpkg)) {
  file.remove(fish_meta_gpkg)
}

sf::st_write(
  fish_meta_out,
  fish_meta_gpkg,
  layer = fish_meta_layer,
  delete_dsn = TRUE,
  quiet = TRUE
)

message("Fish meta GPKG overwritten with richness fields:")
message(fish_meta_gpkg)

if (!dir.exists(report_dir)) dir.create(report_dir, recursive = TRUE)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="

script_path <- NULL

if (any(grepl(file_arg, args))) {
  script_path <- sub(file_arg, "", args[grep(file_arg, args)])
} else if (requireNamespace("rstudioapi", quietly = TRUE) &&
           rstudioapi::isAvailable()) {
  script_path <- rstudioapi::getActiveDocumentContext()$path
}

script_name <- if (!is.null(script_path) && script_path != "") {
  tools::file_path_sans_ext(basename(script_path))
} else {
  "unknown_script"
}

report_file <- file.path(report_dir, paste0(script_name, "_report.txt"))

n_total_taxa <- nrow(traits_by_latin)
n_matched_any <- sum(!(is.na(traits_by_latin$FEAS) & is.na(traits_by_latin$SE) & is.na(traits_by_latin$EUFG_proc)))
n_unmatched_any <- n_total_taxa - n_matched_any

src_counts <- traits_by_latin %>%
  mutate(Trait_source = ifelse(is.na(Trait_source), "Unassigned", Trait_source)) %>%
  count(Trait_source, Trait_confidence, name = "n") %>%
  arrange(desc(n))

unmatched_vec <- traits_by_latin %>%
  filter(is.na(FEAS) & is.na(SE) & is.na(EUFG_raw)) %>%
  arrange(LATIN_NAME) %>%
  pull(LATIN_NAME)

report_lines <- c(
  "===============================================",
  "      SPECIES TRAITS LOOKUP – PROCESS REPORT    ",
  "===============================================",
  "",
  paste("Date run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "--------------- SUMMARY ------------------------",
  paste("Total unique taxa analysed:", n_total_taxa),
  paste("Taxa with any FEAS/SE/EUFG assigned:", n_matched_any),
  paste("Taxa with no FEAS/SE/EUFG assigned:", n_unmatched_any),
  paste("Duplicated LATIN_NAME in input taxa:", n_dup),
  "",
  "--------------- ASSIGNMENT SOURCES -------------"
)

report_lines <- c(
  report_lines,
  apply(src_counts, 1, function(r) paste(" -", r[["Trait_source"]], "|", ifelse(is.na(r[["Trait_confidence"]]), "NA", r[["Trait_confidence"]]), ":", r[["n"]]))
)

report_lines <- c(
  report_lines,
  "",
  "--------------- UNASSIGNED TAXA ----------------"
)

if (length(unmatched_vec) == 0) {
  report_lines <- c(report_lines, "All taxa received FEAS/SE/EUFG values.")
} else {
  report_lines <- c(
    report_lines,
    paste("Count:", length(unmatched_vec)),
    "",
    paste(" -", unmatched_vec)
  )
}

report_lines <- c(
  report_lines,
  "",
  "--------------- METHOD NOTES -------------------",
  "Trait filling hierarchy applied:",
  " 1) Exact FEAS species match (High confidence)",
  " 2) Genus-level inference (mode EUFG, mean FEAS/SE; Medium confidence; requires dominance threshold)",
  " 3) Family-level inference (mode EUFG, mean FEAS/SE; Low confidence; requires dominance threshold)",
  " 4) FishBase habitat/diadromy inference for remaining species only (Low confidence; conservative rules)",
  "",
  "EUFG fields written:",
  " EUFG_raw  = value as stored in FEAS database",
  " EUFG_proc = cleaned single-token guild code for analysis",
  " EUFG_full = human-readable guild name from EUFG_proc",
  "",
  "==============================================="
)

writeLines(report_lines, report_file)

message("Report written to:")
message(report_file)



































############################################
###### FISH TRAIT RICHNESS - STANDALONE ####
############################################
###### Calculates and adds:
###### - SPP_RICH_UKconcern
###### - SPP_RICH_commercial   (Commercial_score >= 2)
###### - SPP_RICH_estuary_resident
###### - SPP_RICH_migratory_estuary
############################################

if (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(sf)
  library(stringr)
})

options(warnPartialMatchArgs = TRUE)

# ==========================================
# File paths
# ==========================================
wd.main <- "C:/Users/benph/Desktop/GIS/OFL_outputs/"

fish_csv   <- file.path(wd.main, "2_A_bdiv_fish.csv")
taxa_csv   <- file.path(wd.main, "2_A_bdiv_fish_meta_taxa_traits.csv")
meta_gpkg  <- file.path(wd.main, "2_A_bdiv_fish_meta_covars.gpkg")

out_gpkg   <- file.path(wd.main, "2_A_bdiv_fish_meta_trait_richness.gpkg")
out_layer  <- "2_A_bdiv_fish_meta_trait_richness"
report_txt <- file.path(wd.main, "2_A_bdiv_fish_meta_trait_richness_report.txt")

# ==========================================
# Read inputs
# ==========================================
fish_dat <- readr::read_csv(fish_csv, show_col_types = FALSE)
taxa_dat <- readr::read_csv(taxa_csv, show_col_types = FALSE)

gpkg_layers <- sf::st_layers(meta_gpkg)
meta_layer <- gpkg_layers$name[1]
meta_dat <- sf::st_read(meta_gpkg, layer = meta_layer, quiet = TRUE)

# ==========================================
# Clean / harmonise keys
# ==========================================
fish_dat <- fish_dat %>%
  transmute(
    SAMPLE_ID  = as.character(SAMPLE_ID),
    TAXON_NAME = str_squish(as.character(TAXON_NAME)),
    COUNT      = suppressWarnings(as.numeric(COUNT))
  )

taxa_dat <- taxa_dat %>%
  transmute(
    SPECIES_NAME            = str_squish(as.character(SPECIES_NAME)),
    UK_concern_flag         = as.character(UK_concern_flag),
    Commercial_score        = suppressWarnings(as.numeric(Commercial_score)),
    EUFG_proc               = str_squish(as.character(EUFG_proc))
  ) %>%
  distinct(SPECIES_NAME, .keep_all = TRUE)

meta_dat <- meta_dat %>%
  mutate(
    SAMPLE_ID = as.character(SAMPLE_ID)
  )

# ==========================================
# Join fish counts to traits
# ==========================================
fish_traits <- fish_dat %>%
  left_join(
    taxa_dat,
    by = c("TAXON_NAME" = "SPECIES_NAME")
  ) %>%
  mutate(
    present = !is.na(COUNT) & COUNT > 0
  )

# ==========================================
# Quick checks
# ==========================================
n_overlap_ids <- length(intersect(unique(fish_traits$SAMPLE_ID), unique(meta_dat$SAMPLE_ID)))

unmatched_taxa <- fish_traits %>%
  filter(is.na(UK_concern_flag) & is.na(Commercial_score) & (is.na(EUFG_proc) | EUFG_proc == "NA")) %>%
  distinct(TAXON_NAME) %>%
  arrange(TAXON_NAME)

cat("\n================ CHECKS =====================\n")
cat("Distinct fish SAMPLE_ID: ", dplyr::n_distinct(fish_traits$SAMPLE_ID), "\n")
cat("Distinct meta SAMPLE_ID: ", dplyr::n_distinct(meta_dat$SAMPLE_ID), "\n")
cat("Overlap SAMPLE_ID vs SAMPLE_ID: ", n_overlap_ids, "\n")
cat("Unmatched taxa after trait join: ", nrow(unmatched_taxa), "\n")

if (nrow(unmatched_taxa) > 0) {
  cat("First unmatched taxa (up to 20):\n")
  print(head(unmatched_taxa, 20))
}

# ==========================================
# Presence/absence at sample x species level
# Richness counts species once per sample
# ==========================================
fish_pa <- fish_traits %>%
  filter(present) %>%
  distinct(SAMPLE_ID, TAXON_NAME, .keep_all = TRUE)

# ==========================================
# Summarise requested richness metrics
# ==========================================
richness_by_sample <- fish_pa %>%
  group_by(SAMPLE_ID) %>%
  summarise(
    SPP_RICH_UKconcern = n_distinct(TAXON_NAME[UK_concern_flag == "Y"]),
    SPP_RICH_commercial = n_distinct(TAXON_NAME[!is.na(Commercial_score) & Commercial_score >= 2]),
    SPP_RICH_estuary_resident = n_distinct(TAXON_NAME[EUFG_proc == "ES"]),
    SPP_RICH_migratory_estuary = n_distinct(TAXON_NAME[
      EUFG_proc %in% c("FM", "DI", "DI-AN", "DI-CA", "DI-AM")
    ]),
    .groups = "drop"
  )

# ==========================================
# Join to fish meta
# ==========================================
meta_out <- meta_dat %>%
  left_join(
    richness_by_sample,
    by = c("SAMPLE_ID" = "SAMPLE_ID")
  ) %>%
  mutate(
    SPP_RICH_UKconcern = ifelse(is.na(SPP_RICH_UKconcern), 0L, as.integer(SPP_RICH_UKconcern)),
    SPP_RICH_commercial = ifelse(is.na(SPP_RICH_commercial), 0L, as.integer(SPP_RICH_commercial)),
    SPP_RICH_estuary_resident = ifelse(is.na(SPP_RICH_estuary_resident), 0L, as.integer(SPP_RICH_estuary_resident)),
    SPP_RICH_migratory_estuary = ifelse(is.na(SPP_RICH_migratory_estuary), 0L, as.integer(SPP_RICH_migratory_estuary))
  )

# ==========================================
# Validation
# ==========================================
cat("\n================ OUTPUT CHECK ===============\n")
cat("Rows in original meta: ", nrow(meta_dat), "\n")
cat("Rows in output meta:   ", nrow(meta_out), "\n")

n_joined <- sum(meta_out$SAMPLE_ID %in% richness_by_sample$SAMPLE_ID)
cat("Meta rows with joined richness summaries: ", n_joined, "\n")

cat("\nSummary of new fields:\n")
print(
  meta_out %>%
    st_drop_geometry() %>%
    summarise(
      min_UKconcern = min(SPP_RICH_UKconcern, na.rm = TRUE),
      max_UKconcern = max(SPP_RICH_UKconcern, na.rm = TRUE),
      min_commercial = min(SPP_RICH_commercial, na.rm = TRUE),
      max_commercial = max(SPP_RICH_commercial, na.rm = TRUE),
      min_estuary_resident = min(SPP_RICH_estuary_resident, na.rm = TRUE),
      max_estuary_resident = max(SPP_RICH_estuary_resident, na.rm = TRUE),
      min_migratory_estuary = min(SPP_RICH_migratory_estuary, na.rm = TRUE),
      max_migratory_estuary = max(SPP_RICH_migratory_estuary, na.rm = TRUE)
    )
)

# ==========================================
# Write output
# ==========================================
if (file.exists(out_gpkg)) {
  file.remove(out_gpkg)
}

sf::st_write(
  meta_out,
  out_gpkg,
  layer = out_layer,
  delete_dsn = TRUE,
  quiet = TRUE
)

cat("\nOutput written to:\n")
cat(out_gpkg, "\n")
cat("Layer name:\n")
cat(out_layer, "\n")

# ==========================================
# Write report
# ==========================================
report_lines <- c(
  "===============================================",
  " FISH TRAIT RICHNESS - STANDALONE SCRIPT REPORT ",
  "===============================================",
  "",
  paste("Date run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "--------------- INPUTS ------------------------",
  paste("Fish CSV:", fish_csv),
  paste("Taxa CSV:", taxa_csv),
  paste("Meta GPKG:", meta_gpkg),
  paste("Meta layer read:", meta_layer),
  "",
  "--------------- KEYS --------------------------",
  "Fish key: SAMPLE_ID",
  "Fish taxon field: TAXON_NAME",
  "Taxa join field: SPECIES_NAME",
  "Meta key: SAMPLE_ID",
  "",
  "--------------- NEW FIELDS --------------------",
  "SPP_RICH_UKconcern         = richness of taxa where UK_concern_flag == 'Y'",
  "SPP_RICH_commercial        = richness of taxa where Commercial_score >= 2",
  "SPP_RICH_estuary_resident  = richness of taxa where EUFG_proc == 'ES'",
  "SPP_RICH_migratory_estuary = richness of taxa where EUFG_proc in c('FM','DI','DI-AN','DI-CA','DI-AM')",
  "",
  "--------------- CHECKS ------------------------",
  paste("Distinct fish SAMPLE_ID:", dplyr::n_distinct(fish_traits$SAMPLE_ID)),
  paste("Distinct meta SAMPLE_ID:", dplyr::n_distinct(meta_dat$SAMPLE_ID)),
  paste("Overlap SAMPLE_ID vs SAMPLE_ID:", n_overlap_ids),
  paste("Unmatched taxa after trait join:", nrow(unmatched_taxa)),
  "",
  "--------------- OUTPUT ------------------------",
  paste("Output GPKG:", out_gpkg),
  paste("Output layer:", out_layer),
  "==============================================="
)

writeLines(report_lines, report_txt)

cat("Report written to:\n")
cat(report_txt, "\n")
