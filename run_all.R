# Runs the complete analysis in order. Run from the repository root.
scripts <- sort(list.files("scripts", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE))
for (s in scripts) {
  message("Running ", s)
  source(s, echo = FALSE)
}
