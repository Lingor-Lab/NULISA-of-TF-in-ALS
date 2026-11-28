# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 03_clinical_tables.R: Table 1, Table 2, sex-disaggregated table,
# Supplementary Tables 1 and 3.
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

# complete cohort (ALS and controls, n = 58)
cohort <- Clinical_Data %>% mutate(Diagnosis = droplevels(Diagnosis))

# primary TF ALS-control cohort without high-volume TF samples (n = 50)
cohort_basal <- cohort %>% filter(Tears == "basal")

summary_stats <- list(all_continuous()  ~ "{mean} ({sd}) {median} {min} {max}",
                      all_categorical() ~ "{n} ({p}%)")

## Table 1: Descriptive statistics of the study cohort --------------------------
table1 <- cohort %>%
  select(Diagnosis, AAP, Sex, Eye_disease_binary, Eye_medication_binary, CL, RL_total) %>%
  tbl_summary(statistic = summary_stats, digits = all_continuous() ~ 1)

as_tibble(table1) %>% write.csv("tables/Table1_descriptive_statistics_whole_cohort.csv")

# Multiple linear regression of wetting length on group, adjusted for age and sex
# (p value of the group term; used as custom test in gtsummary::add_p)
test_lm_age_sex <- function(data, variable, by, ...) {
  fit <- lm(reformulate(c(by, "AAP", "Sex"), response = variable), data = data)
  tibble(p.value = car::Anova(fit, type = "III")[by, "Pr(>F)"],
         method  = "Multiple linear regression adjusted for age and sex")
}

# Chi-square test of any vs. none (categories shown in the table, tested as yes/no)
test_chisq_binary <- function(data, variable, by, ...) {
  any_value <- !(as.character(data[[variable]]) %in% c("0", "No"))
  tibble(p.value = chisq.test(table(data[[by]], any_value))$p.value,
         method  = "Chi-square test (yes vs. no)")
}

# Fisher's exact test of any vs. none (categories shown in the table, tested as yes/no)
test_fisher_binary <- function(data, variable, by, ...) {
  any_value <- !(as.character(data[[variable]]) %in% c("0", "No"))
  tibble(p.value = fisher.test(table(data[[by]], any_value))$p.value,
         method  = "Fisher's exact test (yes vs. no)")
}

## Table 2: Participants of the primary TF ALS-control analysis (n = 50) --------
# A = t-test, B = chi-square test, C = Fisher's exact test,
# D = multiple linear regression adjusted for age and sex
cohort_basal %>%                                    # normality of age per group
  group_by(Diagnosis) %>%
  summarise(shapiro_p_value = shapiro.test(AAP)$p.value)

table2 <- cohort_basal %>%
  select(Diagnosis, AAP, Sex, Eye_disease_cat, Eye_medication, CL, Site,
         DD, AAO, ALSFRSR_1, PR, VC_percent, NfL, RL_total) %>%
  tbl_summary(by = Diagnosis, statistic = summary_stats, digits = all_continuous() ~ 1) %>%
  add_p(test = list(AAP ~ "t.test",                                                    # A (Welch)
                    Sex ~ "chisq.test",                                                # B
                    c(Eye_disease_cat, Eye_medication) ~ test_chisq_binary,            # B (yes vs. no)
                    CL ~ "fisher.test",                                                # C
                    RL_total ~ test_lm_age_sex),                                       # D
        include = c(AAP, Sex, Eye_disease_cat, Eye_medication, CL, RL_total),
        pvalue_fun = \(x) style_pvalue(x, digits = 3))

as_tibble(table2) %>% write.csv("tables/Table2_descriptive_statistics_ALS_vs_CTRL.csv")

## Sex-disaggregated descriptive statistics -------------------------------------
table_sex <- cohort %>%
  mutate(Group = interaction(Diagnosis, Sex, sep = " / ", lex.order = TRUE),
         `High-volume TF` = case_when(Tears == "reflex" ~ "Yes",
                                      Tears == "basal"  ~ "No",
                                      TRUE ~ NA_character_)) %>%
  select(Group, AAP, Eye_disease_cat, Eye_medication, CL, Site,
         ALSFRSR_1, VC_percent, NfL, RL_total, DD, AAO, PR, `High-volume TF`) %>%
  tbl_summary(by = Group,
              statistic = list(all_continuous()  ~ "{mean} ({sd}); {median} [{min}, {max}]",
                               all_categorical() ~ "{n} ({p}%)"),
              digits = all_continuous() ~ 1,
              missing = "ifany")

as_tibble(table_sex) %>% write.csv("tables/Table_descriptive_statistics_by_sex.csv")

## Supplementary Table 1: Inflammatory and CSF parameters, ALS vs. control ------
table_inflammation <- Clinical_Data %>%
  filter(Diagnosis %in% c("ALS", "CTRL")) %>%
  mutate(Diagnosis = factor(Diagnosis, levels = c("ALS", "CTRL"))) %>%
  select(Diagnosis, ZZ, Qalb, Leukos, CRP) %>%
  tbl_summary(by = Diagnosis,
              type = all_continuous() ~ "continuous2",
              statistic = all_continuous() ~ c("{N_miss}", "{mean} ± {sd}",
                                               "{median} [{min}–{max}]"),
              missing = "no",
              label = list(ZZ ~ "ZZ", Qalb ~ "Qalb", Leukos ~ "Leukocytes", CRP ~ "CRP")) %>%
  add_p(test = all_continuous() ~ "wilcox.test",
        pvalue_fun = \(x) style_pvalue(x, digits = 3)) %>%
  modify_header(label = "**Parameter**", all_stat_cols() ~ "**{level}**",
                p.value = "**p value**") %>%
  bold_labels()

table_inflammation %>%
  as_flex_table() %>%
  flextable::save_as_docx(path = "tables/SuppTable1_inflammation.docx")

## Supplementary Table 3: Cohort by low vs. high TF volume (n = 58) ------------
# A = t-test, B = Fisher's exact test, C = Mann-Whitney U test,
# D = multiple linear regression adjusted for age and sex
tableS3 <- cohort %>%
  select(Tears, AAP, Sex, Eye_disease_cat, Eye_medication, CL, Diagnosis, Site,
         ALSFRSR_1, DD, RL_total) %>%
  tbl_summary(by = Tears, statistic = summary_stats, digits = all_continuous() ~ 1) %>%
  add_p(test = list(AAP ~ "t.test",                                                     # A (Welch)
                    c(Sex, CL, Diagnosis) ~ "fisher.test",                              # B
                    c(Eye_disease_cat, Eye_medication) ~ test_fisher_binary,            # B (yes vs. no)
                    c(ALSFRSR_1, DD) ~ "wilcox.test",                                   # C
                    RL_total ~ test_lm_age_sex),                                        # D
        test.args = c(ALSFRSR_1, DD) ~ list(exact = FALSE, correct = FALSE),            # no continuity correction
        include = -Site,
        pvalue_fun = \(x) style_pvalue(x, digits = 3))

as_tibble(tableS3) %>% write.csv("tables/SuppTable3_descriptive_statistics_basal_vs_reflex.csv")
