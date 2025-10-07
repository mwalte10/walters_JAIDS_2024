## ---------------------------
##
## Script name: 01b_process_WCA_data.R
##
## Purpose of script: take dataset from 00_generate_data.R and
##
## Author: Maggie Walters
##
## Date Created: 2023-10-03
##
## Email: mwalters@ic.ac.uk
##
## ---------------------------
##
## Notes:
##
##
## ---------------------------

######Load in libraries
rm(list = ls())
library(data.table)
library(dplyr)
library(ggplot2)
library(stringr)
library(ggpubr)
library(ggside)

devtools::install_github("mrc-ide/eppasm")

function_fp <- 'C:/Users/mwalters/Documents/Papers/cov_ratios_triangulation/comp_functions.R'
source(function_fp)

dt <- fread("C:/Users/mwalters/Documents/Papers/cov_ratios_triangulation/data/processed//combined_data_archive.csv")
dt[source == 'spec', source := 'spectrum']
dt[,lower := NULL] ; dt[,upper := NULL]
dt[,value := round(value, 5)]
dt <- unique(dt)
dt[,V1 := NULL]
dt[loc == 'Malawi' & source == 'hhs', year := 2016]
dt[ loc == 'Swaziland'& source == 'hhs', year := 2016]
dt[ loc == 'United Republic of Tanzania'& source == 'hhs', year := 2017]
dt[loc == 'Zambia'& source == 'hhs', year := 2016]
dt <- dt[loc != 'Myanmar']
dt <- dt[loc != 'Belarus']
dt[var == 'prev_w1549' & source == 'spectrum', value := value_hiv]
dt[,value_hiv := NULL]

y <- fread('C:/Users/mwalters/Documents/Papers/cov_ratios_triangulation/country.csv')[,2:3]
colnames(y) <- unlist(y[1,])
y <- y[-1,]

##get UNAIDS regions
x <- fread('C:/Users/mwalters/Documents/Papers/cov_ratios_triangulation/data/pmtct_coverage_eline.csv')
region <- x[,.(E_Count, Region)]
region <- unique(region)
region[E_Count == 'Cote dIvoire', E_Count := "Côte d'Ivoire"]
map <- data.table(Region = unique(region$Region), short_lab = c('AP', 'EECA', 'MENA', 'ESA', 'LA', 'WCENA', 'C', 'WCA', 'x'))


dt <- merge(dt, y, by = 'loc')
dt <- merge(dt, region, by.x = c('country'), by.y = 'E_Count')
dt <- merge(dt, map, by = 'Region')


##################
#Create new fp_map
##################
pjnz <- list.files('C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Documents/Data/paed_mkw/SPECTRUM FILES/WCA/', full.names = T)
pjnz = 'C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Documents/Data/paed_mkw/FROM UNAIDS//SPECTRUM FILES/WCA/bfa_changes/burkina_faso_2023_v2.pjnz'

fp_map <- data.table(loc = 'Burkina Faso',
                     spec_pjnz_fp =  pjnz)



save <- data.table()
for(i in 1:nrow(fp_map)){
  ##PREVALENCE
  spec_pjnz_fp = fp_map$spec_pjnz_fp[i]
  specres <- eppasm::read_hivproj_output(spec_pjnz_fp)
  specres_hiv <- (specres$hivnum.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums())
  specres_pop <- specres$totpop.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums()
  years = names(specres_hiv)
  specres <- data.table(specres)
  specres <- specres[,.(year = years, var = 'prev_w1549', ageasentered = '15-49' , value = specres_hiv / specres_pop, source = 'spectrum', loc = fp_map$loc[i])]
  save = rbind(save, specres, fill = T)

  ##ART COVERAGE
  spec_pjnz_fp = fp_map$spec_pjnz_fp[i]
  specres <- eppasm::read_hivproj_output(spec_pjnz_fp)
  specres <- (specres$artnum.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums()) /
    specres$hivnum.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums()
  years = names(specres)
  specres <- data.table(specres)
  specres <- specres[,.(year = years, var ='artcov_w1549', ageasentered = '15-49' , value = specres, source = 'spectrum', loc = fp_map$loc[i])]
  save <- rbind(specres, save, fill = T)

  ##PREG PREV
  spec_pjnz_fp = fp_map$spec_pjnz_fp[i]
  specres <- eppasm::read_hivproj_output(spec_pjnz_fp)
  specres <- data.table(value = specres$hivpregwomen / specres$births, var = 'hiv_prev_preg', year = names(specres$births), source = 'spectrum', ageasentered = '15-49')
  specres[,loc := fp_map$loc[i]]
  save <- rbind(specres, save, fill = T)

  ##PMTCT COVERAGE
  spec_pjnz_fp = fp_map$spec_pjnz_fp[i]
  spec_pmtct <- input_pmtct(pjnz = spec_pjnz_fp)
  specres <-eppasm::read_hivproj_output(spec_pjnz_fp)
  specres_hiv_preg_women <- specres$hivpregwomen

  #already on pmtct
  spec_onart <- spec_pmtct["pmtct_alreadyart_number",]
  spec_onart_prop <- spec_onart / specres_hiv_preg_women

  #starting art
  spec_initart <- spec_pmtct["pmtct_artbefore4weeks_number",] + spec_pmtct["pmtct_artafter4weeks_number",]
  spec_initart_prop <- spec_initart / specres_hiv_preg_women

  ##total coverage
  spec_pmtct <- colSums(spec_pmtct)
  spec_pmtct_prop <- spec_pmtct / specres_hiv_preg_women

  spec_pmtct_coverage <- data.table(rbind(cbind(value = spec_onart_prop, year = names(spec_onart_prop), var = 'onART prop', source  = 'spec'),
                                          cbind(value = spec_initart_prop, year = names(spec_initart_prop), var = 'startART prop', source  = 'spec'),
                                          cbind(value = spec_pmtct_prop, year = names(spec_pmtct_prop), var = 'PMTCT prop', source  = 'spec')))
  spec_pmtct_coverage$value <- as.numeric(spec_pmtct_coverage$value)
  spec_pmtct_coverage[,ageasentered := '15-49']
  save = rbind(save, spec_pmtct_coverage[,loc := fp_map$loc[i]], fill = T)
}


#################
#Create ratios
#################
dt = save
dt <- unique(dt)
dt[source == 'spec', source := 'AIM']
dt[source == 'spectrum', source := 'AIM']
prev_ratio <- dt[var %in% c('prev_w1549', 'hiv_prev_preg') & year %in% 2016:2021,]
prev_ratio <- dcast(prev_ratio, year + ageasentered + source + loc  ~ var, value.var = 'value')
prev_ratio[,ratio := prev_w1549 / hiv_prev_preg]
prev_ratio[source == 'spectrum', source := 'AIM']
prev_ratio[, met := 'Prevalence']

####Calculate treatment ratio
trt_ratio <- dt[var %in% c('artcov_w1549', 'onART prop', 'PMTCT prop') & year %in% 2016:2021,]
trt_ratio <- dcast(trt_ratio, year + ageasentered + source + loc  ~ var, value.var = 'value')
trt_ratio[,ratio := artcov_w1549 / `onART prop`]
trt_ratio[source == 'spectrum', source := 'AIM']
trt_ratio[,met := 'Treatment']

trt_ratio[,ratio := artcov_w1549 / `PMTCT prop`]


ratio <- rbind(prev_ratio, trt_ratio, fill = T)


bfa <- dt[year < 2023& var %in% c('artcov_w1549', 'onART prop', 'startART prop', 'PMTCT prop')]
bfa[,year := as.integer(year)]
bfa_save <- bfa[var %in%  c('artcov_w1549', 'onART prop', 'startART prop', 'PMTCT prop') ]
#######
##plot treatment curves
########
ggplot(bfa[year > 1999], aes(year, value, col = as.factor(var))) + geom_line() + facet_wrap(~loc, scales = 'free') + ylim(0,1)


bfa_wide <- dcast(bfa, year + source + ageasentered + loc ~ var, value.var = 'value')
#####Using notes from looking at the treatment coverages in relation to each other, excluding any countries where treatment coverage looks iffy
bfa_wide_train <- bfa_wide[loc %in% c('Burkina Faso') & year < 2015]


lm_pmtct <- lm(( `PMTCT prop`) ~  artcov_w1549 , data = bfa_wide_train)

ratio_art_pmtct = predict(lm_pmtct, data.table(artcov_w1549 = bfa[ var == 'artcov_w1549',value]))
ratio_art_pmtct <- data.table(year =  bfa[var == 'artcov_w1549',year], loc =  bfa[ var == 'artcov_w1549', loc], rat = ratio_art_pmtct)
bfa_wide <- merge(bfa_wide, ratio_art_pmtct, by = c('year', 'loc'), all.x = T)
bfa_wide[!is.na(rat), new_pmtct :=  rat]
bfa_wide <- bfa_wide[year > 1999]
bfa_wide[,rat := NULL]

lm_onart <- lm((`onART prop`) ~  `PMTCT prop`, data = bfa_wide_train)
ratio_onart = predict(lm_onart, data.table( `PMTCT prop` = bfa[var == 'PMTCT prop',value]))
ratio_onart <- data.table(year = bfa[var == 'PMTCT prop',year], loc = bfa[var == 'PMTCT prop',loc], rat_onart = ratio_onart)
bfa_wide <- merge(bfa_wide, ratio_onart, by = c('year', 'loc'), all.x = T)
bfa_wide[!is.na(rat_onart), new_onart :=  rat_onart]
bfa_wide[,rat_onart := NULL]

bfa_wide[new_onart < 0 , new_onart := 0]
bfa_wide[new_onart > new_pmtct, new_onart := new_pmtct]
bfa_wide[,new_start_art := new_pmtct - new_onart]


bfa_wide[!is.na(new_pmtct), `PMTCT prop` := new_pmtct]
bfa_wide[!is.na(new_onart), `onART prop` := new_onart]
bfa_wide[!is.na(new_start_art), `startART prop` := new_start_art]

bfa <- bfa_wide[,.(loc, year, artcov_w1549, `onART prop`, `PMTCT prop`, `startART prop`)]
bfa <- melt(bfa, id.vars = c('loc', 'year'))
bfa <- bfa[year %in% 2000:2022,]
bfa[,modelled := T]
bfa_save[,modelled := F]
setnames(bfa_save, 'var', 'variable')
bfa <- rbind(bfa, bfa_save[,.(loc, year, variable, value, modelled)])
var_map <- data.table(variable = c('artcov_w1549', 'onART prop', 'startART prop', 'PMTCT prop'), variable_name = c('ART, women 15-49',
                                                                         'Option B+: ART started before current pregnancy',
                                                                         'Option B+: ART started during current pregnancy',
                                                                         'Total PMTCT'))
bfa <- merge(var_map, bfa, by = 'variable')
bfa[modelled == 'TRUE' & variable == 'artcov_w1549', remove := T]
bfa <- bfa[is.na(remove)]

dt <- fread("C:/Users/mwalters/Documents/Papers/cov_ratios_triangulation/data/processed//combined_data.csv")
laf <- dt[var == 'laf' & year == 2020,.(loc, value)] %>% unique()
laf[,variable_name := 'Total PMTCT']

laf[loc == 'Central African Republic', loc := 'CAR']
laf[loc == 'Democratic Republic of the Congo', loc := 'DRC']


bfa[loc == 'Central African Republic', loc := 'CAR']
bfa[loc == 'Democratic Republic of the Congo', loc := 'DRC']

ggplot(bfa[year > 1999], aes(year, value * 100, color = modelled)) + geom_line() +
  facet_grid(variable_name~loc, labeller = labeller(groupwrap = label_wrap_gen(5))) + theme_bw() +
  theme(axis.text.x = element_text(angle  = 45))


write.csv(bfa[modelled == TRUE,.(variable_name, loc, year, value)], file = 'C:/Users/mwalters/Documents/Papers/cov_ratios_triangulation/suggested_values.csv', row.names = T)






































