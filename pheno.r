## ----globals -------------------------------------------------------------
packages <- c("readxl", "eval.save", "dplyr") 
lapply(packages, require, character.only=T)

# set dirs  
dir <- paths
eval.save.dir(dir$cache)

## ----load.data -------------------------------------------------------------
list.files(dir$data)

## load raw clincal phenotype info 
raw <- read_excel(file.path(dir$data, 
                # updated from Proteomics Infection and Controls 10.11.25.xlsx
                # on 19 Nov. Files identical except for 
                # "composite.outcome..lytics..surgery.or..3m.mortality"
                # I checked by making that var NULL and running all.equal() on the dfs
                "Proteomics Infection and Controls 21.4.26.xlsx")) 
colnames(raw) <- colnames(raw) |>
                make.names()|>
                tolower()
str(raw)

## ----check.old -------------------------------------------------------------
# updated to "Proteomics Infection and Controls 21.4.26.xlsx" on 3 dec 2026
# below is checking which variables differ between old and new (i.e. raw)
old <- read_excel(file.path(dir$data, "Proteomics Infection and Controls 18.11.25.xlsx"))
colnames(old) <- colnames(old) |> make.names()|> tolower()

# vars from old not in new
setdiff(names(old), names(raw))
# [1] "notes"

#those from new not in old
setdiff(names(raw), names(old))
# [1] "complex.on.imaging" "fluid.ldh"          "fluid.glucose"     
# [4] "serum.il.6"         "pleural.il.6"       "supar"

## ----make.pheno -------------------------------------------------------------
pheno <- raw |>          
            mutate(female = sign(sex == "Female"),
					age  = age.at.enrollment) |>
            mutate(infect.fct = {
                factor(
                    ifelse(grepl("SPE", raw$final.diagnosis.1), 1, 
                        ifelse(grepl("CPPE", raw$final.diagnosis.1), 2,
                            ifelse(grepl("utrue|bacterial", raw$final.diagnosis.1), 3, NA))),
					levels = c(1, 2, 3),
					labels = c("control", "inter", "case"))                        
                        }) |>
            mutate(infect.num = as.numeric(infect.fct)) |>
            mutate(infect.bi = sign(infect.num>2)) |>
            mutate(infect.bi.new = {
                idx <- grep("X/renal/u|X/hepatic/u|X/cardiac/u", raw$final.diagnosis.1)
                infect.bi[idx] <- 0
				infect.bi
            }) |>
            mutate(comp.out = composite.outcome..lytics..surgery.or..3m.mortality)|>
			mutate(lytics.bi = ifelse(lytics == "Not recorded", NA, sign(lytics == "Y"))) |>
			mutate(surgery.bi = ifelse(surgery == "Not recorded", NA, sign(surgery == "Y"))) |>

			relocate(patient.id, age, female, infect.fct, infect.num, infect.bi) |>

            eval.save("pheno", redo=T)            
pheno <- eval.ret("pheno")


table(pheno$infect.fct)                
table(pheno$infect.fct, pheno$infect.num)
table(pheno$infect.bi, pheno$infect.num)

table(is.na(pheno$infect.fct))
table(is.na(pheno$infect.num))
table(is.na(pheno$infect.bi))

## check the pheno$infect categories were created correctly
sum(grepl("SPE", pheno$final.diagnosis.1))
sum(grepl("CPPE", pheno$final.diagnosis.1))
sum(grepl("utrue|bacterial", pheno$final.diagnosis.1))

## confirm overlap with infect.fct
table(pheno$infect.fct, grepl("SPE", pheno$final.diagnosis.1))
table(pheno$infect.fct, grepl("CPPE", pheno$final.diagnosis.1))
table(pheno$infect.fct, grepl("utrue|bacterial", pheno$final.diagnosis.1))

# count number of controls added to infect.bi.new
table(pheno$infect.bi, pheno$infect.bi.new, useNA='ifany')

# count the overlap between mortality, lytics, and surgery
pheno |> count(mortality..3m., lytics.bi, surgery.bi)			
# # A tibble: 11 × 4
#    mortality..3m. lytics.bi surgery.bi     n
#             <dbl>     <dbl>      <dbl> <int>
#  1              0         0          0    85
#  2              0         0          1    12
#  3              0         1          0    16
#  4              0         1          1     7
#  5              0        NA          0     4
#  6              0        NA          1     6
#  7              0        NA         NA    94
#  8              1         0          0    14
#  9              1         1          0     2
# 10              1        NA          1     1
# 11              1        NA         NA    24