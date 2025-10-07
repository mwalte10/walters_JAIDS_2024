## ---------------------------
##
## Script name: 01_process_data.R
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
## Notes: This still isn't working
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
library(ragg)
library(ggrepel)
dt <- fread("./data/processed/combined_data_2023.csv")
region <- unique(dt[,.(Region, country, loc)])
y <- fread('./data/available_data_info/country.csv')
##get UNAIDS regions
map <- readRDS('./data/available_data_info/unaids_region_map.RDS')


################################################################################
##Calculate the ratios
################################################################################
####Calculate prev ratio
prev_ratio <- dt[var %in% c('prev_w1549', 'hiv_prev_preg') & year %in% 2000:2022,]
prev_ratio <- dcast(prev_ratio, year + ageasentered + source + loc + Region + country ~ var, value.var = 'value')
prev_ratio[,ratio :=  hiv_prev_preg / prev_w1549 ]
prev_ratio[source == 'hhs', source := 'PHIA survey']
prev_ratio[source == 'spectrum', source := 'AIM']
prev_ratio[, met := 'Prevalence']

####Calculate treatment ratio
trt_ratio <- dt[var %in% c('artcov_w1549', 'onART prop', 'PMTCT prop') & year %in% 2000:2022,]
trt_ratio <- dcast(trt_ratio, year + ageasentered + source +  country + loc + Region ~ var, value.var = 'value')
trt_ratio[,ratio :=  `onART prop` /artcov_w1549 ]
trt_ratio[source == 'hhs', source := 'PHIA survey']
trt_ratio[source == 'spectrum', source := 'AIM']
trt_ratio[,met := 'Treatment']

ratio <- rbind(prev_ratio, trt_ratio, fill = T)

####Calculate pmtct ratio
pmtct_ratio <- copy(trt_ratio)
pmtct_ratio[met == 'Treatment', met := 'PMTCT']
pmtct_ratio[,ratio :=  `PMTCT prop` / artcov_w1549 ]

ratio <- rbind(ratio, pmtct_ratio, fill = T)
ratio <- merge(ratio, map, by = 'Region')
ratio$met <- factor(ratio$met, levels = c('Prevalence', 'Treatment', 'PMTCT'))


dhs <- fread('./data/processed/dhs.csv')
setnames(dhs, 'survyear', 'year')
reg_map <- unique(ratio[,.(Region, country, short_lab)])
dhs <- merge(dhs, reg_map, by = 'country')
ratio[short_lab %in% c('C', 'LA'), short_lab := 'LAC']
ratio <- rbind(dhs[,.(year, country, short_lab, Region, source = 'DHS', met = 'Prevalence', ratio)], ratio, fill = T)
ratio[source == 'AIM' & met == 'Prevalence' & country %in% c("Namibia", "Uganda", "Cameroon") & year == 2017, ratio] %>% mean()

ratio[met == 'Prevalence', met := 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y']
ratio[met == 'Treatment' & ratio > (5.3), remove := T]
ratio[met == 'Treatment' & ratio < (.2), remove := T]
ratio <- ratio[is.na(remove),]
ratio[met == 'Treatment', met := 'ART pre-pregnancy :\nART coverage women 15-49y']
ratio[met == 'PMTCT', met := 'PVT coverage :\nART coverage women 15-49y']
ratio[ratio == 0,ratio := ratio + 0.0001]
save = copy(ratio)
ratio = ratio[!is.na(ratio) & source == 'AIM' ]

bfa = fread('./data/bfa_all_ratios.csv')
bfa[met == 'HIV prevalence pregnant women : HIV prevalence women 15-49y', met :='HIV prevalence pregnant women :\nHIV prevalence women 15-49y' ]
bfa[met == 'PMTCT coverage : ART coverage, 15-49y females', met :='PVT coverage :\nART coverage women 15-49y']
bfa[met == 'ART coverage before\ncurrent pregnancy : ART coverage, 15-49y females ', met := 'ART pre-pregnancy :\nART coverage women 15-49y']
bfa[,V1 := NULL]
bfa[,met := gsub(pattern = 'females', replacement = 'women', met)]
bfa[met == 'ART coverage before current pregnancy : ART coverage, 15-49y women', met := 'ART pre-pregnancy :\nART coverage women 15-49y']
bfa = bfa[year ==2022, .(ratio = (ratio), loc = 'Burkina Faso', short_lab = 'WCA', year, met)]
ratio <- rbind(ratio,bfa, fill = T)
bfa$short_lab <- factor(bfa$short_lab, levels = c('ESA', 'WCA', 'LAC', 'AP', 'EECA', 'WCENA', 'MENA'))
ratio$met <- factor(ratio$met, levels = c('HIV prevalence pregnant women :\nHIV prevalence women 15-49y',
                                          'ART pre-pregnancy :\nART coverage women 15-49y',
                                          'PVT coverage :\nART coverage women 15-49y'))
bfa$met <- factor(bfa$met, levels = c('HIV prevalence pregnant women :\nHIV prevalence women 15-49y',
                                      'ART pre-pregnancy :\nART coverage women 15-49y',
                                      'PVT coverage :\nART coverage women 15-49y'))
ratio[grep('Nigeria,', loc), loc := 'Nigeria']
ratio[grep('Ethiopia,', loc), loc := 'Ethiopia']
ratio[grep('Kenya,', loc), loc := 'Kenya']
ratio[grep('Zimbabwe,', loc), loc := 'Zimbabwe']
ratio <- unique(ratio[,.(Region, loc, short_lab, ratio, year, met, source)])
ratio <- ratio[year == 2022]
ratio[is.na(Region), Region := 'Western and central Africa']

ratio <- ratio[Region %in% c('Latin America', 'Caribbean'), Region := 'Latin America and the Caribbean']
##These were all input as percentage coverage for PVT, so we exclude these.
###NOTE: these should just be taken out during the data prep process
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Argentina')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Australia')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Maldives')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Cyprus')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Denmark')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Netherlands')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Portugal')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Canada')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'France')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Slovenia')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'TFYR Macedonia')]
ratio <- ratio[!(met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & loc == 'Syrian Arab Republic')]

ratio_min = ratio
ratio_inf <- ratio_min[is.infinite(ratio) | is.nan(ratio),]
ratio_min <- ratio_min[!is.infinite(ratio) & !is.nan(ratio),]

##Characterise expected behaivor of ratios
ratio_min[,region_ratio := mean(ratio, na.rm = T), by = c('Region', 'met')]
ratio_min[,region_ratio_lower := region_ratio * 0.75]
ratio_min[,region_ratio_upper := region_ratio * 1.25]
ratio_min[,region_sd := sd(ratio, na.rm = T), by = c('Region', 'met')]
ratio_min[,flag := ifelse(ratio < region_ratio_lower | ratio > region_ratio_upper, 1, 0)]
ratio_min = ratio_min[,.(region_ratio, region_ratio_lower, region_ratio_upper, region_sd, total = sum(flag)), by = c('Region', 'met')]
tab = unique(ratio_min[,.(Region, met, mean = paste0(round(region_ratio,2), ' (', round(region_sd, 2), ')'), bound = paste0('(', round(region_ratio_lower, 2), ' - ', round(region_ratio_upper,2), ')'))])

range <- ratio_min[,.(Region,met, region_ratio, region_ratio_lower, region_ratio_upper)] %>% unique()
ratio <- merge(ratio, range, by = c('met', 'Region'))
ratio[,flag := ifelse(ratio > region_ratio_lower & ratio < region_ratio_upper, F, T)]
ratio[,median := median(ratio), by = c('Region', 'met')]
ratio[,ratio := log(ratio)]
ratio[,mean:= mean(exp(ratio), na.rm = T), by = c('Region', 'met')]
ratio <- ratio[exp(ratio) > 0.05,]
ratio$short_lab <- factor(ratio$short_lab, levels = c('ESA', 'WCA', 'LAC', 'AP', 'EECA', 'WCENA', 'MENA'))
ratio <- ratio[year == 2022]
total <- ratio[,.N, by = c('met',  'short_lab')]

out = ratio[exp(ratio) < region_ratio_lower | exp(ratio) > region_ratio_upper]
out <- unique(out[,.(met, short_lab, loc, year)])
out = out[,.N,by = c('met', 'short_lab')]
out <- merge(out, total, by = c('met', 'short_lab'))
out[,prop := N.x / N.y]
out[,prop := paste0(round(prop * 100, 0), "%")]

##Notes:
######### Higher prevalence among gen pop than pregnant women
####-Albania most transmission comes from hetero sex, may be underreporting MSM https://www.unaids.org/sites/default/files/country/documents/ALB_2020_countryreport.pdf
############-> from 2.6: low HIV testing among pregnant women
####-Georgia: seems driven by MSM https://www.unaids.org/sites/default/files/country/documents/GEO_2020_countryreport.pdf
###########-> 95.1% HIV testing among pregnnat women
####-Kazahkstan: high drug use https://www.un.org/womenwatch/daw/csw/hivaids/Zhusupov.html
#############-> 96.6% of pregnant women tested for HIV? https://apps.who.int/iris/bitstream/handle/10665/349561/WHO-SRH-21.109-eng.pdf
#############->Note this is based off of UNAIDS estimates so kinda circular
####-Tajik: high drug use, and sex partners with PWID https://www.un.org/en/un-chronicle/hiv-epidemic-control-central-asia-still-has-long-way-go

######### Equal prevalence among gen pop and pregnant women
###########-> Have higher LAF than the other group
##-Armenia: 97% of women were infected through heterosexual contacts: https://www.unaids.org/sites/default/files/country/documents/ARM_narrative_report_2015.pdf (>95% PW accessing ANC)
##-Moldova: Available data suggest the epidemic has transitioned from an early
# concentrated epidemic in which the highest rates of transmission were among PWID to an
# advanced concentrated one, in which onward transmission to sexual partners of PWID and
# other key populations has become a source of new infections (https://www.unaids.org/sites/default/files/country/documents/MDA_2020_countryreport.pdf) (high ANC coverage)

out[met == 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y' & short_lab == 'ESA', full_lab := T]
out[is.na(full_lab), full_lab := F]

####both treatment ratios for non african countries are the issue right now.
ratio[met == 'ART pre-pregnancy :\nART coverage women 15-49y' & short_lab == 'WCENA',loc ]%>% sort()
ratio[met == 'PVT coverage :\nART coverage women 15-49y'& short_lab == 'WCENA',loc ]%>% sort()
saveRDS(list(ratio = ratio, bfa = bfa, out = out), './data/plotting_data/figure2.RDS')


##subset to only the most recent DHS survey
mv_out <- NULL
for(met.x in unique(save$met)){
  matched_values <- copy(save)
  mv =matched_values[,.(source, loc, country, short_lab, Region, met, year, ratio)]
  mv <- mv[!is.na(ratio)]
  mv = data.table(mv)
  mv = mv[met == met.x,]
  survs <- mv[source %in% c('DHS', 'PHIA survey'),]
  survs[is.na(loc), loc := country]
  survs_save = copy(survs)
  survs = data.table(survs)
  survs <- survs[,.(year, loc, loc_year = paste0(loc, '_', year))]
  mv[,loc_year := paste0(loc, '_', year)]
  mv <- mv[loc_year %in% survs$loc_year]
  mv <- mv[source == 'AIM']
  mv <- rbind(mv, survs_save, fill = T)
  mv_out <- rbind(mv_out, mv, fill = T)
}
mv = mv_out
saveRDS(mv, './data/plotting_data/appendix_prevalence_survey_data.RDS')

##Bind on with LAF and PMTCT dropout
dt <- dt[Region %in% c('Latin America', 'Caribbean'), Region := 'Latin America and the Caribbean']
prev_ratio <- prev_ratio[Region %in% c('Latin America', 'Caribbean'), Region := 'Latin America and the Caribbean']

dropout <- dt[var %in% c( 'laf')]
dropout[,source := 'AIM']
prev_ratio <- merge(prev_ratio, dropout, by = c('loc', 'year', 'ageasentered', 'source', 'Region'))
prev_ratio <- prev_ratio[year == 2021 & !is.na(ratio) & !is.infinite(ratio),]
prev_ratio[,ratio_region := mean(ratio), by = 'Region']
prev_ratio[,weight := abs(ratio_region - ratio)]
prev_ratio[,close_mean := weighted.mean(value, w = 1/weight, na.rm = T), by = c('var', 'Region')]
prev_ratio_laf <- unique(prev_ratio[var == 'laf'  ,.(Region, met = 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y', round(close_mean,2))])

##Bind on with LAF and PMTCT dropout
trt_ratio <- trt_ratio[Region %in% c('Latin America', 'Caribbean'), Region := 'Latin America and the Caribbean']
trt_ratio <- merge(trt_ratio, dropout, by = c('loc', 'year', 'ageasentered', 'source', 'Region'))
trt_ratio[var == 'laf', var := 'Local adjustment factor']
trt_ratio[var == 'pmtct_retained_alreadyart', var := 'PVT retention rate']
trt_ratio <- trt_ratio[!is.infinite(ratio),]
trt_ratio <- trt_ratio[year == 2021 & !is.na(ratio),]
trt_ratio[,ratio_global := mean(ratio), by = 'Region']
trt_ratio[,weight := abs(ratio - ratio_global)]
trt_ratio[,close_mean := weighted.mean(value, w = 1/weight, na.rm = T), by = c('var', 'Region')]
trt_ratio_laf <- unique(trt_ratio[var == 'Local adjustment factor' ,.(Region, met = 'ART pre-pregnancy :\nART coverage women 15-49y', round(close_mean,2))])
saveRDS(trt_ratio, './data/plotting_data/appendix_laf_art_ratio.RDS')

pmtct_ratio <- pmtct_ratio[Region %in% c('Latin America', 'Caribbean'), Region := 'Latin America and the Caribbean']
pmtct_ratio <- pmtct_ratio[year == 2021 & !is.na(ratio),]
pmtct_ratio <- merge(pmtct_ratio, dropout, by = c('loc', 'year', 'ageasentered', 'source', 'Region'))
pmtct_ratio[,region_mean := mean(ratio), by = c('Region')]
pmtct_ratio[,region_upper := 1.25, by = c('Region')]
pmtct_ratio[,region_lower :=0.75, by = c('Region')]
pmtct_ratio[,weight := abs(ratio - 1)]
pmtct_ratio[,close_mean := weighted.mean(value, w = 1/weight, na.rm = T), by = c('var', 'Region')]
pmtct_ratio[,far_mean := weighted.mean(value, w = weight, na.rm = T), by = c('var', 'Region')]
pmtct_ratio_laf <- unique(pmtct_ratio[var == 'laf' ,.(Region, met = 'PVT coverage :\nART coverage women 15-49y', round(close_mean,2))])
saveRDS(pmtct_ratio, './data/plotting_data/appendix_laf_art_at_delivery_ratio.RDS')

tab <- merge(tab, prev_ratio_laf, all.x = T)
tab <- merge(tab, trt_ratio_laf, all.x = T)
tab <- merge(tab, pmtct_ratio_laf, all.x = T)
tab[!is.na(V3), laf := V3]
tab[!is.na(V3.x), laf := V3.x]
tab[!is.na(V3.y), laf := V3.y]
tab <- tab[,.(Region, met, mean, bound, laf)]
tab$Region <- factor(tab$Region, levels = c('Eastern and southern Africa', 'Western and central Africa', 'Latin America and the Caribbean', 'Asia and the Pacific', 'Eastern Europe and central Asia',
                                            'Western and central Europe and North America', 'Middle East and North Africa'))
tab = tab[order(met, Region),]
write.csv(tab, './figures/table1.csv', row.names = F)

################################################################################
##Figure 3
################################################################################
##Pull out kenya, eth, and zimbabwe and aggregate these to the national level
subnats <- dt[(country %in% c('Kenya', 'Ethiopia', 'Zimbabwe')) & var %in% c('hiv_preg_women_count', 'PMTCT num', 'art_num', 'artcov_w1549')]
subnats <- subnats[,.(value = sum(value)), by = c('Region', 'loc', 'year', 'var', 'country')]
subnats <- dcast(subnats, Region + loc + country + year ~ var, value.var = 'value')
setnames(subnats, 'art_num', 'hiv_pop1549')
subnats[,art_pop1549 := artcov_w1549 * hiv_pop1549]
subnats <- melt(subnats[,.(Region, country, year, `PMTCT num`, hiv_pop1549, hiv_preg_women_count, art_pop1549)], id.vars = c('Region', 'country', 'year'))
subnats <- subnats[,.(value = sum(value)), by = c('Region', 'country', 'year', 'variable')]
subnats <- dcast(subnats, Region + country + year ~ variable, value.var = 'value')
subnats <- subnats[,.(Region, country, year, artcov_w1549 = art_pop1549 / hiv_pop1549, `PMTCT prop` = `PMTCT num` / hiv_preg_women_count)]
subnats <- melt(subnats, id.vars = c('Region', 'country', 'year'))

dt <- dt[!(country %in% c('Kenya', 'Ethiopia', 'Zimbabwe')) ]
dt <- rbind(dt, subnats, fill = T)
region_map <- region[,.(Region, loc = country)]

trt = dt[var %in% c('artcov_w1549', 'PMTCT prop') & source == 'spectrum',.(year, var, ageasentered, loc, spectrum = value)]
trt <- dcast(unique(trt), year + ageasentered + loc ~ var, value.var = 'spectrum')
trt <- trt[year == 2022,]
trt <- merge(trt, region_map, by = 'loc')
setnames(trt, 'PMTCT prop', 'pmtct')
trt[,diff := pmtct - artcov_w1549]
trt <- melt(trt, id.vars = c('loc', 'year', 'diff', 'ageasentered', 'Region'))
trt[,line_color := ifelse(diff >0, 'PVT > ART', 'ART > PVT' )]
trt[,variable := ifelse(variable == 'pmtct', 'PVT', 'ART, women 15-49')]
trt <- trt[Region %in% c('Latin America', 'Caribbean'), Region := 'Latin America and the Caribbean']
trt[, flag := ifelse(value > 1.2, T, F)]
trt[,lab := value]
trt <- trt[!is.na(value)]
trt <- trt[!is.na(line_color)]

trt$Region <- factor(trt$Region, levels = c("Eastern and southern Africa", "Western and central Africa",
                                            "Latin America and the Caribbean" , "Asia and the Pacific"  ,
                                            "Eastern Europe and central Asia", "Western and central Europe and North America",
                                            "Middle East and North Africa"))
trt$variable <- factor(trt$variable, levels = c('ART, women 15-49', 'PVT', 'PVT >120%'))

order <- data.table(Region = 'Middle East and North Africa',
                    line_color = 'PVT > ART', loc = 'Kuwait')
order <- rbind(order,
               data.table(Region = 'Western and central Europe and North America',
                          line_color = 'PVT > ART', loc = 'Luxembourg'))
order$Region <- factor(order$Region, levels = c("Eastern and southern Africa", "Western and central Africa",
                                            "Latin America and the Caribbean" , "Asia and the Pacific"  ,
                                            "Eastern Europe and central Asia", "Western and central Europe and North America",
                                            "Middle East and North Africa"))
figure3_data <- list(trt = trt,order =  order)
saveRDS(figure3_data, './data/plotting_data/figure3.RDS')

################################################################################
##Figure 4
################################################################################
bfa_old <- eppasm::read_hivproj_output('C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Documents/Data/paed_mkw/FROM UNAIDS/SPECTRUM FILES/WCA/bfa_changes/burkina_faso_2023_v2.pjnz')
preg_women_old <- bfa_old$hivpregwomen
preg_women_old <- data.table(year = names(preg_women_old), hivpreg = preg_women_old)
save = preg_women_old
save[,births := bfa_old$births]
save[,hiv_prev := colSums(bfa_old$hivnum.f[4:10,])  / colSums(bfa_old$totpop.f[4:10,])]
save[,hiv_pregprev := hivpreg / births]
save <- save[,.(year, met =  'HIV prevalence pregnant women : HIV prevalence women 15-49y',ratio = hiv_pregprev / hiv_prev)]

trt_old <- fread('./data/bfa_orig.csv', header = T)
trt_old <- melt(trt_old, id.vars = '...1')
setnames(trt_old, 'variable', 'year')
trt_old[,value := unlist(gsub(pattern = ',', replacement = '', trt_old$value))]
trt_old <- merge(trt_old, preg_women_old)
trt_old[,cov := as.numeric(value) ]
trt_old[,tot_pmtct:= sum(cov), by = 'year']
setnames(trt_old, '...1', 'PVT regimen')
art_old <- colSums(bfa_old$artnum.f[4:10,])
art_old <- data.table(type = 'ART, women 15-49', value = art_old, year = names(art_old))
trt_old[,modelled := F]

art = art_old
art[,type := 'ART']
save_new = trt_old[`PVT regimen` == 'Option B+: ART started before current pregnancy']
save_new <- save_new[,.(year, cov = cov , tot_pmtct)]
save_new <- melt(save_new, id.vars = 'year')
art <- merge(art, save_new, by = 'year')
art[,ratio := value.y / value.x]
art <- art[,.(year, variable, ratio)]
art[variable == 'cov', met := 'ART coverage before current pregnancy : ART coverage, 15-49y females']
art[variable == 'tot_pmtct', met := 'PMTCT coverage : ART coverage, 15-49y females']
art[,variable := NULL]
save = rbind(save, art)

copy <- trt_old[year< 2015,]
copy[,modelled := F]
copy[,version := 'Modified treatment coverage']


trt_new <- fread('./data/bfa_mod.csv', header = T)
trt_new<- melt(trt_new, id.vars = '...1')
trt_new[,value := unlist(lapply(trt_new$value, gsub, pattern = ',', replacement = ''))]
trt_new$value <- as.integer(trt_new$value)
setnames(trt_new, c('variable', 'value'), c('year', 'cov'))

trt_new[,cov := cov ]
trt_new[,tot_pmtct:= sum(cov), by = 'year']
setnames(trt_new, '...1', 'PVT regimen')
trt_new[,modelled := T]


trt <- rbind(trt_old[,version := 'Programmatic treatment coverage (input)'], trt_new[,version := 'Modified treatment coverage'], copy , fill = T)

trt$year <- (as.character(trt$year))
trt <- trt[,.(year, cov, `PVT regimen`, version, modelled)]

trt$version <- factor(trt$version, levels = c('Programmatic treatment coverage (input)', 'Modified treatment coverage'))
trt$`PVT regimen` <- factor(trt$`PVT regimen`, levels = c('Single dose nevirapine', 'Dual ARV', 'Option A - maternal', 'Option B - triple prophylaxis from 14 weeks',
                                                              'Option B+: ART started during current pregnancy > 4 weeks before delivery',
                                                              'Option B+: ART started before current pregnancy',
                                                              'Option B+: ART started during current pregnancy < 4 weeks before delivery'))


pjnz = 'C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Documents/Data/paed_mkw/FROM UNAIDS/SPECTRUM FILES/WCA/bfa_changes/burkina_faso_2023_v2.pjnz'
specres <- eppasm::read_hivproj_output(pjnz)

##Adjust based on Spectrum output
source('./analysis/model_BFA_coverage.R')
y = readRDS('./data/modelled_art_to_all_women.RDS')
save = copy(trt[,.(year, cov, `PVT regimen`, version)])
save[version == 'Programmatic treatment coverage (input)', version := 'Input programme data']
save[version == 'Modified treatment coverage', version := 'Adjusted PVT input']
trt1 <- copy(save)
trt1[`PVT regimen` == 'Option B+: ART started before current pregnancy' & version == 'Input programme data', cov_alt := y]
setnames(art_old, 'value', 'art')
trt1 <- merge(trt1, art_old, by = 'year')
trt1 <- trt1[version == 'Input programme data']
trt1$year <- as.integer(trt1$year)
trt1 <- merge(trt1, data.table(year = 1970:2030, total_preg = specres$hivpregwomen), by = 'year')
trt1[,cov := cov / total_preg]

trt1_new <- copy(trt1[`PVT regimen` == 'Option B+: ART started before current pregnancy' & version == 'Input programme data',])
trt1_new[`PVT regimen` == 'Option B+: ART started before current pregnancy' & version == 'Input programme data', cov := cov_alt * art]
trt1_new[,art := NULL]
trt1_new[,pop := NULL]
trt1_new_other <- trt1[`PVT regimen` != 'Option B+: ART started before current pregnancy' & version == 'Input programme data']
trt1_new_other[,cov_alt := NULL]
trt1_new[,type := NULL]
trt1_new <- rbind(trt1_new, trt1_new_other, fill = T)
trt1_new[,version := 'Adjusted PVT input']
trt1_new <- trt1_new[,.(year, cov, `PVT regimen`, version)]
trt1_new[,total := sum(cov), by = 'year']
trt1_new[,prop := cov / total]
art_old[,pop :=  colSums(bfa_old$hivnum.f[4:10,])]
art_old[,year := as.integer(year)]
art_old[,art := art / pop]
art_old[,new_pmtct_total := art * 1.006]
trt1_new$year <- as.integer(trt1_new$year)
trt1_new <- merge(trt1_new, art_old[,.(year, new_pmtct_total)], by = 'year')
trt1_new <- trt1_new[,.(year, cov = prop * new_pmtct_total, `PVT regimen`, version, modelled = T)]

trt <- rbind(trt1_new, trt1[version == 'Input programme data'], fill = T)
trt <- trt[(version != 'Modified treatment coverage' )]
trt[,year := as.integer(year)]
trt <- trt[year < 2022]
trt[,total_preg := NULL]
trt[is.na(modelled), modelled := F]

figure4_data <- list(trt = trt,
             art_old = art_old)
saveRDS(figure4_data, './data/plotting_data/figure4.RDS')








