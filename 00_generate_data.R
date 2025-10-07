## ---------------------------
##
## Script name: 00_generate_data.R
##
## Purpose of script: Create a dataset that follows the cascade that centers the prevalence of HIV amongst pregnant women. Requires functions from comp_functions.R
##
## Author: Maggie Walters
##
## Date Created: 2023-10-03
##
## Email: mwalters@ic.ac.uk
##
## ---------------------------
##
## Notes: Maggie this is done, 31/07/2025
##
##
## ---------------------------

######Load in libraries
rm(list = ls())
library(data.table)
library(dplyr)
library(eppasm)

out_fp <- './data/processed/'
function_fp <- './analysis/comp_functions.R'
source(function_fp)

phia_survey_years <- readRDS('./data/available_data_info/phia_survey_years.RDS')
fp_map <- fread('C:/Users/mwalters/OneDrive - Imperial College London/Documents//Papers/cov_ratios_triangulation/data/fp_map_new.csv')
fp_map[,V1 := 1:nrow(fp_map)]
fp_map[loc == 'United Republic of Tanzania', loc := 'Tanzania']
fp_map[country == 'United Republic of Tanzania', country := 'Tanzania']
fp_map[loc == "Cote d'Ivoire"  , loc := "Côte d'Ivoire"]
fp_map[country == "Cote d'Ivoire" , country := "Côte d'Ivoire"]
fp_map[country == 'Swaziland', country := 'Eswatini']
fp_map[loc == 'Swaziland', loc := 'Eswatini']
fp_map[country == 'Saint Kitts and Nevis' , country := "St Kitts and Nevis" ]
fp_map[loc =='Saint Kitts and Nevis', loc := "St Kitts and Nevis" ]

save = fp_map[,.(loc, hhs_dir_bio, hhs_dir_int, program_fp)]
country <- unique(fp_map[,.(loc, country)])
write.csv(country, './data/available_data_info/country.csv', row.names = F)

prev_women <- apply(fp_map, MARGIN = 1, FUN = compare_prev_women_15to49)
prev_women <- rbindlist(prev_women, fill = T)
prev_women[is.na(year) & loc == 'Swaziland', year := phia_survey_years[loc == 'Eswatini',year]]
prev_women[is.na(year) & loc == 'United Republic of Tanzania', year := phia_survey_years[loc == 'Tanzania',year]]
prev_women[is.na(year) , year := phia_survey_years[loc == 'IvoryCoast',year]]
prev_women <- unique(prev_women)
prev_women[year == 2022 & is.na(value),]
prev_women[loc == 'Swaziland', loc := 'Eswatini']
prev_women[loc == 'S\xe3o Tom\xe9 and Pr\xedncipe', loc := 'São Tomé and Príncipe']
prev_women[loc == 'United Republic of Tanzania', loc := 'Tanzania']
prev_women[loc ==  "Saint Kitts and Nevis" , loc := "St Kitts and Nevis" ]
setdiff(unique(fp_map$loc), unique(prev_women[year == 2022,loc]))

art_cov <- apply(fp_map, MARGIN = 1, FUN = compare_art_cov_women_15to49)
art_cov <- rbindlist(art_cov, fill = T)
art_cov[is.na(year) & loc == 'Eswatini', year := phia_survey_years[loc == 'Eswatini',year]]
art_cov[is.na(year) & loc == 'Tanzania', year := phia_survey_years[loc == 'Tanzania',year]]
art_cov[is.na(year) & loc == 'Cameroon', year := phia_survey_years[loc == 'Cameroon', year]]
art_cov[is.na(year) & loc == 'Lesotho', year := phia_survey_years[loc == 'Lesotho', year]]
art_cov[is.na(year) & loc == 'Malawi', year := phia_survey_years[loc == 'Malawi', year]]
art_cov[is.na(year) & loc == 'Namibia', year := phia_survey_years[loc == 'Namibia', year]]
art_cov[is.na(year) & loc == 'Rwanda', year := phia_survey_years[loc == 'Rwanda', year]]
art_cov[is.na(year) & loc == 'Uganda', year := phia_survey_years[loc == 'Uganda', year]]
art_cov[is.na(year) & loc == 'Zambia', year := phia_survey_years[loc == 'Zambia', year]]
art_cov[is.na(year) & loc == "Cote d'Ivoire", year := phia_survey_years[loc == 'IvoryCoast',year]]
art_cov[is.na(year) & loc == 'Kenya', year := phia_survey_years[loc == 'Kenya',year]]
art_cov[is.na(year) & loc == 'Zimbabwe', year := phia_survey_years[loc == 'Zimbabwe',year]]
art_cov[is.na(year) & loc == 'Ethiopia', year := phia_survey_years[loc == 'Ethiopia',year]]
art_cov[year == 2022 & is.na(value),]
art_cov[loc == 'Swaziland', loc := 'Eswatini']
art_cov[loc == 'S\xe3o Tom\xe9 and Pr\xedncipe', loc := 'São Tomé and Príncipe']
art_cov[loc == 'United Republic of Tanzania', loc := 'Tanzania']
art_cov[loc ==  "Saint Kitts and Nevis" , loc := "St Kitts and Nevis" ]
setdiff(unique(fp_map$loc), unique(art_cov[year == 2022,loc]))


#fp_map <- fp_map[-149 ,]
preg_prev <- apply(fp_map, MARGIN = 1, FUN = compare_preg_prev)
preg_prev <- rbindlist(preg_prev, fill = T)
setnames(preg_prev, 'country', 'loc')
preg_prev[year == 2022 & is.na(value),]
preg_prev[loc == 'Swaziland', loc := 'Eswatini']
preg_prev[loc == 'S\xe3o Tom\xe9 and Pr\xedncipe', loc := 'São Tomé and Príncipe']
preg_prev[loc == 'United Republic of Tanzania', loc := 'Tanzania']
preg_prev[loc ==  "Saint Kitts and Nevis" , loc := "St Kitts and Nevis" ]
setdiff(unique(fp_map$loc), unique(preg_prev[year == 2022,loc]))


pmtct_cov <- apply(fp_map, MARGIN = 1, FUN = compare_pmtct_coverage)
pmtct_cov <- rbindlist(pmtct_cov, fill = T)
setnames(pmtct_cov, 'country', 'loc')
pmtct_cov[loc == 'Swaziland', loc := 'Eswatini']
pmtct_cov[loc == 'S\xe3o Tom\xe9 and Pr\xedncipe', loc := 'São Tomé and Príncipe']
pmtct_cov[loc == 'United Republic of Tanzania', loc := 'Tanzania']
pmtct_cov[loc ==  "Saint Kitts and Nevis" , loc := "St Kitts and Nevis" ]
setdiff(unique(fp_map$loc), unique(pmtct_cov[year == 2022,loc]))


dt <- rbind(prev_women, preg_prev ,art_cov, pmtct_cov,fill = T)
dt = unique(dt)

frr <- data.table()
for(x in fp_map$spec_pjnz_fp){
  if(is.na(x)){next}
  y = eppasm::read_hivproj_param(x)$frr_scalar
  years = 2015:2022
  y <- data.table(value = y, year = years, loc = get_subnational_loc(x))
  y <- y[,.(loc, year, ageasentered = '15-49', value, var = 'laf' , source = 'spectrum')]
  frr <- rbind(y, frr, fill = T)
  print(which(x == fp_map$spec_pjnz_fp) / length(fp_map$spec_pjnz_fp))
}

dt <- rbind(dt, frr, fill = T)
dt[is.na(value) & year == 2022]

dt[source == 'spec', source := 'spectrum']
dt[,lower := NULL] ; dt[,upper := NULL]
dt[,value := round(value, 5)]
dt <- unique(dt)
dt[,V1 := NULL]
dt[loc == 'Malawi' & source == 'hhs', year := 2016]
dt[ loc == 'Swaziland'& source == 'hhs', year := 2016]
dt[ loc == 'United Republic of Tanzania'& source == 'hhs', year := 2017]
dt[loc == 'Zambia'& source == 'hhs', year := 2016]
# dt <- dt[loc != 'Myanmar']
# dt <- dt[loc != 'Belarus']
dt[loc == 'Saint Kitts and Nevis', loc := "St Kitts and Nevis" ]
dt[loc == 'S\xe3o Tom\xe9 and Pr\xedncipe', loc := 'São Tomé and Príncipe']
dt[,country := NULL]
dt[loc == 'United Republic of Tanzania', loc := 'Tanzania']
dt[loc == "Côte d'Ivoire"  , loc := "Cote d'Ivoire"]
dt[loc == 'Swaziland', loc := 'Eswatini']

##get UNAIDS regions
region <- readRDS('./data/available_data_info/country_region_map.RDS')
map <- readRDS('./data/available_data_info/unaids_region_map.RDS')

country <- fread('./data/available_data_info/country.csv')
copy <- dt[source == 'hhs']
country =  unique(rbind(country, data.table(loc = copy$loc, country = copy$loc)))
dt <- merge(dt, country, by = 'loc', all.x  = T)

region <- rbind(region,
                data.table(E_Count = c('Swaziland', 'Grenada',
                                       "Lao People's Democratic Republic",
                                       "Libyan Arab Jamahiriya",
                                       "TFYR Macedonia",
                                       "São Tomé and Príncipe",
                                       "St Kitts and Nevis"),
                           Region = c('Eastern and southern Africa',
                                      'Caribbean',
                                      'Asia and the Pacific', 'Middle East and North Africa',
                                      'Western and central Europe and North America',
                                      'Western and central Africa',
                                      'Caribbean')))
region[E_Count ==  "Côte d'Ivoire" , E_Count := "Cote d'Ivoire"]
region[E_Count ==  "United Republic of Tanzania" , E_Count := "Tanzania" ]

dt <- merge(dt, region, by.x = c('country'), by.y = 'E_Count', all.x  = T)
dt <- merge(dt, map, by = 'Region', all.x  = T)
dt[loc == "Cote d'Ivoire", loc := "Côte d'Ivoire" ]
dt[country == "Cote d'Ivoire", country := "Côte d'Ivoire" ]

write.csv(dt, paste0(out_fp,'/combined_data_2023.csv'), row.names= F)



# spec_files <- list.files('C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Documents/Data/Spectrum files/2023 final shared/', full.names = T)
# ##2023 removals:
# spec_files <-  setdiff(spec_files, c('C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Documents/Data/Spectrum files/2023 final shared/Ethiopia.zip',
#                                      'C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Documents/Data/Spectrum files/2023 final shared/Zimbabwe.zip'))

spec_files <- fp_map$spec_pjnz_fp
x <- lapply(spec_files[!is.na(spec_files)], dp_read_incidence_option)
mods <- unlist(x)
mod_dt <- data.table(spec_pjnz_fp = spec_files,
                     model = mods)

dt = fread('./data/available_data_info/country.csv')
save=  copy(dt)
dt[,loc := ifelse(paste0(country, ', ') == loc, country, loc)]
dt[country ==  "Côte d'Ivoire", country := "Cote d'Ivoire"]
dt[loc ==  "Côte d'Ivoire", loc := "Cote d'Ivoire"]
dt[country ==  "United Republic of Tanzania", country := "Tanzania" ]
dt[loc == "United Republic of Tanzania", loc := "Tanzania" ]
dt[country ==  "Swaziland", country := "Eswatini" ]
dt[loc == "Swaziland", loc := "Eswatini" ]
dt <- merge(dt, fp_map[!is.na(spec_pjnz_fp),.(loc, country, spec_pjnz_fp)], by = c('country', 'loc'), all.x = T)
dt <- merge(dt, mod_dt[,.(spec_pjnz_fp, model)], by = c('spec_pjnz_fp'), all.x = T)


region <- readRDS('./data/available_data_info/country_region_map.RDS')
region <- rbind(region,
                data.table(E_Count = c('Tanzania', 'Grenada',
                                       "Lao People's Democratic Republic",
                                       "Libyan Arab Jamahiriya",
                                       "TFYR Macedonia",
                                       "São Tomé and Príncipe",
                                       'St Kitts and Nevis',
                                       "Cote d'Ivoire"),
                           Region = c('Eastern and southern Africa',
                                      'Caribbean',
                                      'Asia and the Pacific', 'Middle East and North Africa',
                                      'Western and central Europe and North America',
                                      'Western and central Africa',
                                      'Caribbean',
                                      'Western and central Africa')))
region[Region %in% c('Caribbean', 'Latin America'), Region := 'Latin America and Caribbean']

mdva = region[grep('Moldova', E_Count),]
mdva <- rbind(mdva[,E_Count := 'Republic of Moldova, Left bank'],
              mdva[,E_Count := 'Republic of Moldova, Right bank'])
region = rbind(region, mdva)
dt = merge(region, dt, by.x = 'E_Count', by.y = 'country', all.y = T)
dt = dt[,.(Region, loc, model)]
dt[is.na(Region)]
dt = dt[order(Region),]
write.csv(dt, paste0(out_fp, '/location_mapping.csv'),row.names = F)




