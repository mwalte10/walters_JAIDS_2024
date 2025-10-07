pjnz = 'C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Public spectrum files/burkina_faso_2023_v3_DV25042023_revsh90.pjnz'
setwd('C:/Users/mwalters/leapfrog/')
devtools::load_all()
library(data.table)

spec <-spectrum_output(file = "C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Public spectrum files/burkina_faso_2023_v3_DV25042023_revsh90_pop1.xlsx", ages =15:49, country = 'burkina faso')
demp <- prepare_leapfrog_demp(pjnz)
hivp <- prepare_leapfrog_projp(pjnz)
specres <- eppasm::read_hivproj_output(pjnz)
fert_mult_by_age <- hivp$fert_mult_by_age
fert_mult_by_age <- rep(c(1.480560, 0.769640, 0.864730, 0.789830, 0.735270,0.735270,0.735270), each = 5)
fert_mult_offart <- hivp$fert_mult_offart
fert_mult_onart <- hivp$fert_mult_onart
tfr <- demp$tfr
asfr <- demp$asfr

art_pop <- data.table(spec$on_treatment)[sex == 'Female']
hiv_pop <- data.table(spec$off_treatment)[sex == 'Female']
dt <- rbind(art_pop[,pop_type := 'ART'], hiv_pop[,pop_type := 'HIV'])

laf_effects <- function(laf_enter = 1){
  dt <- rbind(art_pop[,pop_type := 'ART'], hiv_pop[,pop_type := 'HIV'])
  ##Calc current and previous pop
  dt[,nHIVcurr := sum(pop), by = c('pop_type', 'year', 'age')]
  dt_last <- copy(dt)
  setnames(dt_last, 'nHIVcurr', 'nHIVlast')
  dt_last[,year := year + 1]
  dt_last[,pop := NULL]
  dt <- merge(dt, dt_last, by = c('sex', 'age', 'cd4_cat', 'year', 'transmission', 'pop_type'), all.x = T)

  ##Make previous year pop accessible
  dt_last <- copy(dt[,.(age, cd4_cat, year, transmission, pop_type, pop)])
  dt_last[,year := year + 1]
  setnames(dt_last, 'pop', 'pop_last')
  dt <- merge(dt, dt_last, by = c('age', 'cd4_cat', 'year', 'transmission', 'pop_type'), all.x = T)

  ##calc prev
  totpop <- data.table(melt(specres$totpop[,2,]))
  setnames(totpop, 'value', 'totpop')
  dt <- merge(dt, totpop, by = c('age', 'year'))
  dt[,prev := nHIVcurr / totpop]

  ##bind on fert params
  dt[,laf := laf_enter]
  dt <- merge(dt, data.table(fert_mult_by_age, age = 15:49), by = 'age')
  dt <- merge(dt, data.table(fert_mult_offart, cd4_cat =
                               c("gte500",  "350-500", "250-349", "200-249", "100-199", "50-99", "lte50" )), by = 'cd4_cat')
  dt <- merge(dt, data.table(fert_mult_onart, age = 15:49), by = 'age')

  ##fill Nas
  dt[is.na(pop_last), pop_last := 0]
  dt[is.na(nHIVlast), nHIVlast := 0]

  ##calc df's
  dt[pop_type == 'HIV', df := laf * fert_mult_by_age * fert_mult_offart * 0.5 * (pop + pop_last)]
  dt[pop_type == 'ART' & transmission == 'ARTlte5mo', df := laf * fert_mult_by_age * fert_mult_offart * 0.5 * (pop + pop_last)]
  dt[pop_type == 'ART' & transmission != 'ARTlte5mo', df := laf * fert_mult_onart * 0.5 * (pop + pop_last)]

  dt[,df := df /  (0.5 *nHIVcurr +0.5 * nHIVlast)]

  dt <- merge(dt, data.table(year = 1970:2030, tfr), by = 'year')
  asfr <- demp$asfr
  asfr <- data.table(asfr)
  asfr[,age := 15:49]
  asfr <- data.table(melt(asfr, id.vars = 'age'))
  setnames(asfr, c('variable', 'value'), c('year', 'asfr'))
  asfr[,year := as.integer(as.character(year))]
  asfr[,sum_asfr := sum(asfr), by = 'year']
  dt <- merge(dt, asfr, by = c('age', 'year'))
  dt[,births :=  0.5 * (nHIVcurr + nHIVlast) * tfr * df / (df * prev + 1 - prev) * asfr / sum_asfr]
  dt[,births := ifelse(is.na(births), 0, births)]

  art_births <- dt[pop_type == 'ART',.(year, births)]
  art_births <- art_births[,(births = sum(births)), by = 'year']

  ##Will be easier to align HIV births and then subtract out art births I think
  hiv_births <- dt[pop_type != 'ART',.(year, births)]
  hiv_births <- hiv_births[,(births = sum(births)), by = 'year']

  art_births[,laf := laf_enter]
  out <- list(art_births)

  return(out)
}

y <- laf_effects(laf_enter = 2.15)
saveRDS(y, 'C:/Users/mwalters/Documents/Papers/cov_ratios_triangulation/data/modelled_art_to_all_women.RDS')

