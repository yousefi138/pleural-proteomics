## ----fig-assoc -------------------------------------------------------------
packages <- c("eval.save","dplyr", "tableone", "kableExtra") 
lapply(packages, require, character.only=T)

dir <- paths
eval.save.dir(dir$cache)

## ----load.data -------------------------------------------------------------
## retrieve batch info for project
batch <- eval.ret(paste("batch", project, sep="."))

## pheno restricted to those with proteins passing qc
pheno <- eval.ret("pheno") |>
			left_join(batch, by = c("patient.id" = "sample_id")) |>  

           ## keep only samples passing qc
            filter(excluded == FALSE) |>
			filter(sampleqc == "PASS") |>

			filter(!is.na(comp.out))

## ----tableone -------------------------------------------------------------
is_factor_like <- function(x, max_levels = 10) {
  # Check if character or factor
  if (is.character(x) || is.factor(x)) {
    return(TRUE)
  }
  
  # For numeric variables, check if discrete with few levels
  if (is.numeric(x)) {
    n_unique <- length(unique(na.omit(x)))
    return(n_unique <= max_levels)
  }
  
  # Other types are not factor-like
  return(FALSE)
}

vars <- c("age", "female","infect.bi.new", 
		"lytics", "surgery", "mortality..3m.", "comp.out")

cat.test <- sapply(pheno[,vars], is_factor_like)

cat <- vars[cat.test]
cont <- vars[!cat.test]
tab <- CreateTableOne(data = pheno, 
						vars = c(cont,cat), 
						factorVars = cat)
tab_mat <- print(tab, printToggle = F, noSpaces = T, showAllLevels = F)
kable(tab_mat, format = "html") |>
	kable_styling(bootstrap_options = c("striped", "hover", "condensed"), full_width = FALSE)
