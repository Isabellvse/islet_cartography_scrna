setwd("/work/islet_cartography_scrna/data_raw/")
library(readr)
library(here)
library(tidyverse)
library("GEOquery")
library(openxlsx)

# Avrahami ------------------------------------------------------------------
avrahami_meta <- read.xlsx(here("meta/Avrahami_meta_raw.xlsx"))

read_delim(here("wget/Avrahami_filereport_read_run_PRJNA666806_tsv.txt")) |>
  select(sample = sample_title, fastq_ftp, fastq_md5, run_alias) |>
  mutate(sample = str_replace(sample, ": ", "_"),
         fastq_ftp = paste0("ftp://", fastq_ftp),
         file_name = dplyr::case_when(base::grepl("_r1", run_alias) ~ base::paste0(sample,"_1.fq.gz"),
                                      base::grepl("_r2", run_alias) ~ base::paste0(sample,"_2.fq.gz"))) |>
  dplyr::filter(sample %in% avrahami_meta$sample) |>
  dplyr::select(sample, file_name, fastq_ftp, fastq_md5) |>
  write_delim(delim = "\t", file = here("wget/Avrahami.wget"),
              col_names = FALSE, append = FALSE)

# Baron -------------------------------------------------------------------
read_delim(here("wget/Baron_filereport_read_run_PRJNA328774_tsv.txt")) |>
  dplyr::select(sample = sample_title, fastq_ftp, fastq_md5, run_alias) |>
  dplyr::filter(!grepl("mouse", sample)) |>
  tidyr::separate_rows(c(fastq_ftp, fastq_md5), sep = ";") |>
  dplyr::mutate(sample = snakecase::to_snake_case(stringr::str_remove(sample, "human pancreatic islets, ")),
                fastq_ftp = base::paste0("ftp://", fastq_ftp),
                run = str_extract(run_alias, "[r][1-4]"),
                file_name = base::paste0(sample, "_", run),
                file_name = dplyr::case_when(BiocGenerics::grepl("_1.fastq.gz", fastq_ftp) ~ base::paste0(file_name, "_R1.fq.gz"),
                                             BiocGenerics::grepl("_2.fastq.gz", fastq_ftp) ~ base::paste0(file_name, "_R2.fq.gz"))) |>
  dplyr::select(sample, file_name, fastq_ftp, fastq_md5) |>
  write_delim(delim = "\t", file = here("wget/Baron.wget"),
              col_names = FALSE, append = FALSE)

# Camunas -----------------------------------------------------------------
read_delim(here("wget/Camunas_filereport_read_run_PRJNA513339_tsv.txt")) |>
  select(sample_title, fastq_ftp, fastq_md5) |>
  mutate(sample_title = str_remove_all(sample_title,
                                       ", pancreatic cells for patch-seq")) |>
  separate_longer_delim(cols = c(fastq_ftp, fastq_md5), delim = ";") |>
  mutate(file_title = case_when(grepl("_1.fastq.gz", fastq_ftp) ~ paste0(sample_title, "_R1.fq.gz"),
                                grepl("_2.fastq.gz", fastq_ftp) ~ paste0(sample_title, "_R2.fq.gz")),
         fastq_ftp = paste0("ftp://", fastq_ftp)) |>
  relocate(file_title, .after = sample_title) |>
  filter(sample_title %in% c_3$sample) |>
  write_delim(delim = "\t", file = here("wget/Camunas.wget"),
              col_names = FALSE, append = FALSE)


# Dai ---------------------------------------------------------------------
read.delim(here("wget/Dai_filereport_read_run_PRJNA692244_tsv.txt")) |>
  select(sample = sample_title, fastq_ftp, fastq_md5) |>
  dplyr::mutate(sample = stringr::str_remove(sample, "pancreatic cells for patch-seq \\["),
                sample = stringr::str_remove(sample, "\\]")) |>
  separate_longer_delim(cols = c(fastq_ftp, fastq_md5), delim = ";") |>
  mutate(file_title = case_when(grepl("_1.fastq.gz", fastq_ftp) ~ paste0(sample, "_R1.fq.gz"),
                                grepl("_2.fastq.gz", fastq_ftp) ~ paste0(sample, "_R2.fq.gz")),
         fastq_ftp = paste0("ftp://", fastq_ftp)) |>
  relocate(file_title, .after = sample) |>
  write_delim(delim = "\t", file = here("wget/Dai.wget"),
              col_names = FALSE, append = FALSE)


# Enge --------------------------------------------------------------------
enge <- read.delim(here("wget/Enge_filereport_read_run_PRJNA322355_tsv.txt"))
enge |> select(sample = sample_title, fastq_ftp, fastq_md5) |>
  tidyr::separate_rows(c(fastq_ftp, fastq_md5), sep = ";") |>
  dplyr::mutate(fastq_ftp = base::paste0("ftp://", fastq_ftp),
                file_name= dplyr::case_when(
                  stringr::str_detect(fastq_ftp, "_1.fastq.gz") ~ paste0(sample, "_R1.fq.gz"),
                  stringr::str_detect(fastq_ftp, "_2.fastq.gz") ~ paste0(sample, "_R2.fq.gz")),
                age = sub("_.*", "", sample)) |>
  dplyr::filter(!age %in% c("1yr", "5yr", "6yr")) |>
  dplyr::relocate(file_name, .before = fastq_ftp) |>
  write_delim(delim = "\t", file = here("wget/Enge.wget"),
              col_names = FALSE, append = FALSE)



# Gurp --------------------------------------------------------------------
gurp <- read.delim(here("wget/Gurp_filereport_read_run_PRJNA633387_tsv.txt"))
gurp |>
  dplyr::select(sample = experiment_title,
                fastq_ftp,
                fastq_md5) |>
  tidyr::separate_rows(c(fastq_ftp, fastq_md5), sep = ";") |>
  dplyr::mutate(
    donor_number = stringr::str_extract(sample, "donor \\d") |>  stringr::str_extract("\\d"),
    cell_type = dplyr::case_when(
      stringr::str_detect(sample, "gamma and epsilon") ~ "GammaEpsilon",
      stringr::str_detect(sample, "delta") ~ "Delta"),
    sample = base::paste0("Donor", donor_number, "_", cell_type),
    file_name= dplyr::case_when(
      stringr::str_detect(fastq_ftp, "_1.fastq.gz") ~ paste0(sample, "_R1.fq.gz"),
      stringr::str_detect(fastq_ftp, "_2.fastq.gz") ~ paste0(sample, "_R2.fq.gz")),
    fastq_ftp = base::paste0("ftp://", fastq_ftp)) |>
  dplyr::select(sample, file_name, fastq_ftp, fastq_md5) |>
  write_delim(delim = "\t", file = here("wget/Gurp.wget"),
              col_names = FALSE, append = FALSE)



# HPAP fluidigm -----------------------------------------------------------
df_um <-readxl::read_xlsx(here("meta/HPAP/Donor_Summary_176.xlsx")) %>%
  dplyr::filter(!clinical_diagnosis %in% c("T1DM", "T1D control", "Recent T1DM Unsuspected", "T1DM or MODY, undetermined", "T1DM (recent DKA)"),
                !age_years < 20)

# Import scRNA-seq metadata from 2023, and only keep t2d and control samples
# add SAMP numbers to name in fluidigm samples
# according to README file, I set the path
df_rna_2023 <- readxl::read_xlsx(here("meta/HPAP/PancDB_scRNA-seq_metadata_2023-12-22.xlsx")) %>%
  dplyr::filter(DonorID %in% df_um$donor_ID) %>%
  separate_rows(SequenceRawDataFiles, sep = ",") |>
  separate_rows(SequenceRawDataFiles, sep = ";") |>
  separate_rows(SAMP, sep = "\\|") |>
  separate_rows(Run, sep = ",") |>
  dplyr::distinct() |>
  dplyr::mutate(method = case_when(ReagentKit == "Fluidigm C1 800HT mRNA" ~ "fluigidm_c1",
                                   ReagentKit == "10X-Chromium-GEX-3p-v3.1" ~ "v3.1",
                                   ReagentKit == "10X-Chromium-GEX-3p-v3" ~ "v3"),
                SequenceRawDataFiles = stringr::str_replace_all(string= SequenceRawDataFiles,
                                                                pattern = "Upenn_scRNAseq/fastq/", replacement = ""),
                SequenceRawDataFiles = str_replace( SequenceRawDataFiles, "\\[SAMP\\]", SAMP),
                url = paste0("https://hpapdata.faryabilab.com/", DonorID, "/Islet%20Studies/Islet%20molecular%20phenotyping%20studies/Single-cell%20RNAseq/Upenn_scRNAseq/fastq/",SequenceRawDataFiles)) %>%
  dplyr::select(sample_flui = SAMP, sample  = DonorID, name = SequenceRawDataFiles, url, method) |>
  dplyr::filter(!grepl('I1|I2', name))

# extract different methods
df_rna_2023 |>
  dplyr::filter(method == "fluigidm_c1") |>
  dplyr::mutate(sample_flui = paste0("cell_", sample_flui),
                name = paste0(sample_flui, ".fq.gz")) |>
  dplyr::select(-method, ) |>
  dplyr::relocate(sample, .after = url) |>
  dplyr::distinct() |>
  write_delim(delim = "\t", file = here("wget/HPAP_fluidigm.wget"),
              col_names = FALSE, append = FALSE)


# HPAP_10x ----------------------------------------------------------------
# remove sample HPAP-061 as fastq files for this does not excists
df_rna_2023 |>
  dplyr::filter(!method == "fluigidm_c1") |>
  dplyr::distinct() |>
  dplyr::filter(!sample == "HPAP-061") |>
  write_delim(delim = "\t", file = here("wget/HPAP_10x.wget"),
              col_names = FALSE, append = FALSE)


# HPAP_patch_2022 ---------------------------------------------------------
readxl::read_xlsx(here("meta/HPAP/PancDB_Stanford_scRNA-seq_metadata_2022-06-15.xlsx")) |>
  dplyr::filter(`Donor ID` %in% df_um$donor_ID) %>%
  tidyr::separate_rows(`Sequence raw data files`, sep = ",") |>
  dplyr::mutate(method = case_when(`Reagent kit` == "Smartseq 2" ~ "smart_seq2"),
                url = paste0("https://hpapdata.faryabilab.com/", `Donor ID`, "/Islet%20Studies/Islet%20molecular%20phenotyping%20studies/Single-cell%20RNAseq/Stanford_scRNAseq/",`Sequence raw data files`)) %>%
  dplyr::select(sample = `Donor ID`, id = `SAMP (Cell ID)`, name =`Sequence raw data files`, url) |>
  dplyr::mutate(file_name= dplyr::case_when(
    stringr::str_detect(name, "R1") ~ paste0(id, "_R1"),
    stringr::str_detect(name, "R2") ~ paste0(id, "_R2")),
    name = paste0(file_name, ".fq.gz")) |>
  dplyr::distinct() |>
  dplyr::select(!file_name) |>
  dplyr::relocate(sample, .after = url) |>
    write_delim(delim = "\t", file = here("wget/HPAP_patch_22.wget"),
                col_names = FALSE, append = FALSE)


# HPAP_patch_2023 ---------------------------------------------------------
# Import patch-seq metadata from 2023, and only keep t2d and control samples
# in this excel file there is a "pull" error, where smart-seq 2 becomes, 3, 4, 5, 6 etc..
# this data is in the standford folder
# remove corrupted cell: HPAP-106_patchseq_plateS_7B_R2_fastq-data.fastq.gz, name in file plateS_7B
readxl::read_xlsx(here("meta/HPAP/PancDB_Patch-seq_sequencing_metadata_2023-12-22.xlsx")) %>%
  dplyr::filter(`HPAP ID` %in% df_um$donor_ID) %>%
  tidyr::separate_rows(`Sequence raw data files`, sep = "(?<=\\.fastq\\.gz),?(?=HPAP)") |> # split the string at each occurrence of .fastq.gz, optionally followed by a comma, and only if it is followed by "HPAP".
  dplyr::mutate(method = case_when(`Reagent kit` == "Smartseq 2" ~ "smart_seq2",
                                   grepl("Smartseq", `Reagent kit` ) ~ "smart_seq2"),
                url = paste0("https://hpapdata.faryabilab.com/", `HPAP ID`, "/Islet%20Studies/Islet%20physiology%20studies/Electrophysiology/Patch-Seq%20studies/Patch-Seq%20sequencing/", `Sequence raw data files`)) %>%
  dplyr::select(sample= `HPAP ID`, id = `SAMP (Cell ID)`,  name =`Sequence raw data files`,url) |>
  dplyr::mutate(file_name = dplyr::case_when(
    stringr::str_detect(name, "R1") ~ paste0(id, "_R1"),
    stringr::str_detect(name, "R2") ~ paste0(id, "_R2")),
    name = paste0(file_name, ".fq.gz")) |>
  dplyr::distinct() |>
  dplyr::select(!file_name) |>
  dplyr::relocate(sample, .after = url) |>
  dplyr::filter(!name %in% c("plateS_7B_R1.fq.gz", "plateS_7B_R2.fq.gz")) |>
  write_delim(delim = "\t", file = here("wget/HPAP_patch_23.wget"),
              col_names = FALSE, append = FALSE)


# Kang --------------------------------------------------------------------
kang <- read.delim(here("wget/Kang_filereport_read_run_PRJNA900882_tsv.txt"))
kang |> dplyr::select(sample = sample_title, sra_ftp, sra_md5, run_alias) |>
  dplyr::filter(!base::grepl("Mouse", sample)) |>
  dplyr::mutate(sample = stringr::str_remove(sample, "Human Pancreatic Islet "),
                sample = stringr::str_remove(sample, "human Pancreatic Islet "),
                sample = stringr::str_replace(sample, " ", "_"),
                sample_title = dplyr::case_when(base::grepl("_r1", run_alias) ~ base::paste0(sample, "_run1.sra"),
                                                base::grepl("_r2", run_alias) ~ base::paste0(sample, "_run2.sra")),
                sra_ftp = base::paste0("ftp://", sra_ftp)) |>
  dplyr::select(sample, sample_title, sra_ftp, sra_md5) |>
  write_delim(delim = "\t", file = here("wget/Kang.wget"),
              col_names = FALSE, append = FALSE)

# Lawlor ------------------------------------------------------------------
lawlor <- read.delim(here("wget/Lawlor_filereport_read_run_PRJNA323853_tsv.txt"))
lawlor_meta <- readxl::read_xlsx(here("meta/Lawlor_meta_raw.xlsx")) |>
  dplyr::select(donor, single_cell_preparation)
# Only keep cells where we know where each donor is from
# they are joined by run, because that is the only thing that connects
# cell id and donor id, I assume that 1st, 2nd, 3rd etc stands for library preparations, like C1, C2, C3 and C4 does in
# the meta data

lawlor |>
  dplyr::select(sample = sample_alias, fastq_ftp, fastq_md5) |>
  dplyr::mutate(single_cell_preparation = case_when(
    grepl("1st", sample) ~ "C1",
    grepl("2nd", sample) ~ "C2",
    grepl("3rd", sample) ~ "C3",
    grepl("4th", sample) ~ "C4",
    grepl("5th", sample) ~ "C5",
    grepl("6th", sample) ~ "C6",
    grepl("7th", sample) ~ "C7",
    grepl("8th", sample) ~ "C8",
    grepl("9th", sample) ~ "C9",
    grepl("10th", sample) ~ "C10",
    grepl("11th", sample) ~ "C11",
    grepl("12th", sample) ~ "C12",
    grepl("13th", sample) ~ "C13",
    TRUE  ~ sample)) |>
  dplyr::right_join(y = lawlor_meta) |>
  dplyr::mutate(fastq_ftp = base::paste0("ftp://", fastq_ftp),
                file_name= base::paste0(sample, ".fq.gz")) |>
  dplyr::relocate(file_name, .after = "sample") |>
  dplyr::select(!single_cell_preparation) |>
  dplyr::distinct() |>
  write_delim(delim = "\t", file = here("wget/Lawlor.wget"),
              col_names = FALSE, append = FALSE)

# Muraro ------------------------------------------------------------------
muraro <- read.delim(here("wget/Muraro_filereport_read_run_PRJNA337935_tsv.txt"))
muraro |>
  dplyr::select(sample = sample_title, sra_ftp, sra_md5) |>
  dplyr::mutate(sample = str_remove(sample, ", live sorted cells,"),
                sample = str_replace_all(sample, " ", "_")) |>
  dplyr::mutate(file_name = paste0(sample, ".sra"),
                sra_ftp = paste0("ftp://", sra_ftp)) |>
  dplyr::relocate(file_name, .after = sample) |>
  write_delim(delim = "\t", file = here("wget/Muraro.wget"),
              col_names = FALSE, append = FALSE)

# Motakis -----------------------------------------------------------------
m <- getGEO(filename = here("meta/raw/Motakis/GSE221156_series_matrix.txt"))
m <- phenoData(m)@data

m <- m |>
  select(sample_title = title,
         characteristics_ch1.2) |>
  mutate(characteristics_ch1.2 = str_remove(characteristics_ch1.2, "chemistry: ") |>
           tolower())

read_delim(here("wget/Motakis_filereport_read_run_PRJNA913127_tsv.txt")) |>
  select(sample_title, sra_ftp, sra_md5, run_alias) |>
  left_join(y = m) |>
  mutate(sample_title = str_replace(sample_title, "/", "_"),
         file_name = case_when(grepl("_r1", run_alias) ~ paste0(sample_title, "_run1.sra"),
                                  grepl("_r2", run_alias) ~ paste0(sample_title, "_run2.sra"),
                                  grepl("_r3", run_alias) ~ paste0(sample_title, "_run3.sra"),
                                  grepl("_r4", run_alias) ~ paste0(sample_title, "_run4.sra")),
         sra_ftp = paste0("ftp://", sra_ftp)) |>
  select(sample_title, file_name, sra_ftp, sra_md5, characteristics_ch1.2) |>
  write_delim(delim = "\t", file = here("wget/Motakis.wget"),
              col_names = FALSE, append = FALSE)


# Segerstolpe -------------------------------------------------------------
segerstolpe <- read.delim(here("meta/raw/Segerstolpe/E-MTAB-5061.sdrf.txt"))
segerstolpe |> select(sample = `Source.Name`, fastq_ftp = "Comment.FASTQ_URI.") |>
  dplyr::mutate(file_name = base::paste0(sample, ".fq.gz"))|>
  dplyr::relocate(file_name, .before = fastq_ftp) |>
  write_delim(delim = "\t", file = here("wget/Segerstolpe.wget"),
              col_names = FALSE, append = FALSE)


# Shrestha  ---------------------------------------------------------------
shrestha <- read.delim(here("wget/Shrestha_filereport_read_run_PRJNA761336_tsv.txt"))

# Son ---------------------------------------------------------------------
son <- utils::read.delim(here("wget/Son_filereport_read_run_PRJNA386507_tsv.txt"))

son |>
  dplyr::select(sample_title, fastq_ftp, fastq_md5) |>
  dplyr::mutate(sample_title = stringr::str_split(sample_title, " ", simplify = TRUE)[,1],
                fastq_ftp = paste0("ftp://", fastq_ftp),
                file_title = paste0(sample_title, ".fq.gz")) |>
  dplyr::select(sample_title, file_title, fastq_ftp, fastq_md5) |>
  readr::write_delim(delim = "\t", file = here("wget/Son.wget"),
                     col_names = FALSE, append = FALSE)


# Wang --------------------------------------------------------------------
wang <- read.delim(here("wget/Wang_filereport_read_run_PRJNA325005_tsv.txt"))
wang_meta <- readxl::read_xlsx(here::here("meta/Wang_meta_raw.xlsx"))

wang |>
  dplyr::select(sample = sample_title, fastq_ftp, fastq_md5, run_alias) |>
  dplyr::mutate(sample = stringr::str_replace(sample, " ", "_"),
                sample = stringr::str_replace(sample, pattern = "::", "_"),
                file_name = dplyr::case_when(base::grepl("_r1", run_alias) ~ base::paste0(sample,"_1.fq.gz"),
                                             base::grepl("_r2", run_alias) ~ base::paste0(sample,"_2.fq.gz"),
                                             base::grepl("_r3", run_alias) ~ base::paste0(sample,"_3.fq.gz")),
                fastq_ftp = base::paste0("ftp://", fastq_ftp)) |>
  dplyr::filter(sample %in% wang_meta$sample) |>
  dplyr::relocate(file_name, .before = "fastq_ftp") |>
  dplyr::select(-run_alias) |>
  write_delim(delim = "\t", file = here("wget/Wang.wget"),
              col_names = FALSE, append = FALSE)


# Wang_Sander -------------------------------------------------------------
wang_sander_meta <- readxl::read_xlsx(here("meta/Wang_Sander_meta_raw.xlsx"))
wang_sander <- read.delim(here("wget/Wang_Sander_filereport_read_run_PRJNA822928_tsv.txt"))

wang_sander |>
  dplyr::filter(library_strategy == "RNA-Seq") |>
  dplyr::select(sample = sample_title, fastq_ftp, fastq_md5) |>
  tidyr::separate_rows(c(fastq_ftp, fastq_md5), sep = ";") |>
  dplyr::mutate(file_name = dplyr::case_when(grepl("_1.fastq.gz", fastq_ftp) ~ base::paste0(sample, "_R1.fq.gz"),
                                             grepl("_2.fastq.gz", fastq_ftp) ~ base::paste0(sample, "_R2.fq.gz")),
                fastq_ftp = paste0("ftp://", fastq_ftp)) |>
  dplyr::relocate(file_name, .before = "fastq_ftp") |>
  write_delim(delim = "\t", file = here("wget/Wang_Sander.wget"),
              col_names = FALSE, append = FALSE)


wang_sander |>
  dplyr::filter(library_strategy == "RNA-Seq") |>
  dplyr::select(sample = sample_title, sra_ftp, sra_md5) |>
  dplyr::mutate(sra_ftp = paste0("ftp://", sra_ftp),
                file_name = base::paste0(sample, ".sra")) |>
  dplyr::relocate(file_name, .before = "sra_ftp") |>
  write_delim(delim = "\t", file = here("wget/Wang_Sander_sra.wget"),
              col_names = FALSE, append = FALSE)


# Xin ---------------------------------------------------------------------
xin_wget <- read.delim(here("wget/Xin_filereport_read_run_PRJNA322072_tsv.txt"))
xin <- getGEO(filename = here("meta/raw/Xin/GSE81608_series_matrix.txt"), getGPL = FALSE)
xin <- phenoData(xin)@data

xin_donor <- xin |>
  select(sample_title = title,
         donor = `donor id:ch1`) |>
  mutate(donor = str_replace_all(donor, " ", ""))

xin_wget |>
  select(sample_title, fastq_ftp, fastq_md5) |>
  left_join(y = xin_donor) |>
  mutate(sample_title = paste0(donor, "_", str_remove(sample_title, "Pancreatic islet cell sample ")),
         file_title = paste0(sample_title, ".fq.gz"),
         fastq_ftp = paste0("ftp://", fastq_ftp))|>
  select(sample_title, file_title, fastq_ftp, fastq_md5) |>
  write_delim(delim = "\t", file = here("wget/Xin.wget"),
              col_names = FALSE, append = FALSE)


# Zhang -------------------------------------------------------------------
zhang_wget <- utils::read.delim(here("wget/Zhang_filereport_read_run_PRJNA802837_tsv.txt")) |>
  dplyr::select(sample_title, fastq_ftp, fastq_md5) |>
  tidyr::separate_rows(c(fastq_ftp, fastq_md5), sep = ";") |>
  dplyr::mutate(file_title = dplyr::case_when(grepl("_1.fastq.gz", fastq_ftp) ~ paste0(sample_title, "_R1.fq.gz"),
                                             grepl("_2.fastq.gz", fastq_ftp) ~ paste0(sample_title, "_R2.fq.gz")),
                fastq_ftp = paste0("ftp://", fastq_ftp)) |>
  dplyr::select(sample_title, file_title, fastq_ftp, fastq_md5) |>
  readr::write_delim(delim = "\t", file = here("wget/Zhang.wget"),
              col_names = FALSE, append = FALSE)



