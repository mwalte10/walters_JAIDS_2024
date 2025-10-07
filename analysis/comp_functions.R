library(data.table)
library(dplyr)
library(survey)

compare_prev_women_15to49 <- function(x){

  loc = unlist(x['loc'])
  country = loc
  spec_pjnz_fp = unlist(x['spec_pjnz_fp'])
  hhs_dir_bio = unlist(x['hhs_dir_bio'])

  ##pull spectrum results from pop_1.xlsx files, TODO: make this more generalizable
  if(!file.exists(spec_pjnz_fp)){
    # return(NULL)
  }
  if(!is.na(spec_pjnz_fp)){
    specres <- eppasm::read_hivproj_output(spec_pjnz_fp)
    country <- get_subnational_loc(spec_pjnz_fp)
    specres_hiv <- (specres$hivnum.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums())
    specres_pop <- specres$totpop.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums()
    years = names(specres_hiv)
    specres <- data.table(specres)
    specres <- specres[,.(year = years, var = 'prev_w1549', ageasentered = '15-49' , value = specres_hiv / specres_pop, source = 'spectrum', loc = country, specres_hiv, specres_pop)]
  }else{
    specres = NULL
  }

  ##pull in hhs
  if(hhs_dir_bio != '0' & !is.na(hhs_dir_bio)){
    adultbio <- read.csv(hhs_dir_bio)
    wtname <- 'btwt'
    adultbio <- adultbio %>%
      filter(bt_status == 1) %>%
      mutate(across(contains(wtname), as.double))
    ### Create survey object, JK2
    # Recode analytic outcomes to 0/1
    vars <- c('hivstatusfinal',  'aware')
    svydata <- adultbio
    for(i in 1:length(vars)){
      varname <- vars[i]
      if(is.factor(svydata[,varname])) {
        svydata[,varname] <- as.numeric(levels(svydata[,varname]))[svydata[,varname]]
        # coerces factor variables to numeric before recoding
      }
      svydata[,varname][(svydata[,varname]==2)] <- 0
    }
    # Extract analytic variables, base weights and JK replicate weights
    # and create survey object,
    # specifying variance estimation method "JK" and JK coefficients=1
    svydata1 <- svrepdesign(
      variables=svydata[,vars],
      weights=svydata[,paste0(wtname,0)],
      repweights=svydata[,grep(wtname,names(svydata))][,-1],
      type="JKn", scale=1, rscales=1)
    ### Conduct analyses using survey weights
    # HIV prevalence
    res <- svyciprop(~I(hivstatusfinal==1),
                     design=svydata1,
                     method="mean",level=0.95,df=25)
    svyyr <- fread('C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Documents/Data/paed_mkw/PREVALENCE/PHIA/survey_years.csv')
    setnames(svyyr, 'loc', 'loc.x')
    svyyr <- data.table(svyyr)
    svyyr = svyyr[loc.x == country,year]

    hhs <- data.table(year = svyyr, ageasentered = '15-49', value = res[[1]], lower = attr(res, 'ci')[1], upper = attr(res, 'ci')[2], source = 'hhs', var = 'prev_w1549', loc = country)
  }else{
    hhs <- NULL
  }

  out <- rbind(specres, hhs, fill = T)
  print(as.integer(x['V1'])/ nrow(fp_map))
  return(out)
}

compare_art_cov_women_15to49 <- function(x){
  loc = unlist(x['loc'])
  country = loc
  spec_pjnz_fp = unlist(x['spec_pjnz_fp'])
  hhs_dir_bio = unlist(x['hhs_dir_bio'])

  ##pull spectrum results from pop_1.xlsx files, TODO: make this more generalizable
  if(!is.na(spec_pjnz_fp)){
    specres <- eppasm::read_hivproj_output(spec_pjnz_fp)
    country <- get_subnational_loc(spec_pjnz_fp)
    specres.x <- (specres$artnum.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums()) /
      specres$hivnum.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums()
    years = names(specres.x)
    specres.x <- data.table(specres.x)
    specres.x <- specres.x[,.(year = years, var ='artcov_w1549', ageasentered = '15-49' , value = specres.x, source = 'spectrum', loc = country)]
    specres <- rbind(specres.x,
                     data.table(year = years, var = 'art_num', ageasentered = '15-49', value = specres$artnum.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums(), source = 'spectrum', loc = country),
                     data.table(year = years, var = 'art_num', ageasentered = '15-49', value = specres$hivnum.f[c('15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49'),] %>% colSums(), source = 'spectrum',  loc = country))

  }else{
    specres = NULL
  }
  ##pull in hhs
  if(hhs_dir_bio != 0 & !is.na(hhs_dir_bio)){
    adultbio <- read.csv(hhs_dir_bio)
    wtname <- 'btwt'
    adultbio <- adultbio %>%
      filter(bt_status == 1) %>%
      mutate(across(contains(wtname), as.double))
    svyyr <- NA

    ### Create survey object, JK2
    # Recode analytic outcomes to 0/1
    vars <- c('hivstatusfinal',  'arvstatus')
    svydata <- adultbio
    for(i in 1:length(vars)){
      varname <- vars[i]
      if(is.factor(svydata[,varname])) {
        svydata[,varname] <- as.numeric(levels(svydata[,varname]))[svydata[,varname]]
        # coerces factor variables to numeric before recoding
      }
      svydata[,varname][(svydata[,varname]==2)] <- 0
    }
    # Extract analytic variables, base weights and JK replicate weights
    # and create survey object,
    # specifying variance estimation method "JK" and JK coefficients=1
    svydata1 <- svrepdesign(
      variables=svydata[,vars],
      weights=svydata[,paste0(wtname,0)],
      repweights=svydata[,grep(wtname,names(svydata))][,-1],
      type="JKn", scale=1, rscales=1)
    ### Conduct analyses using survey weights
    # HIV prevalence
    svydata1 <- subset(svydata1, hivstatusfinal == 1)
    res <- svyciprop(~I(arvstatus==1),
                     design=svydata1,
                     method="mean",level=0.95,df=25)
    loc.x = unlist(x['loc'])

    hhs <- data.table(value = res[[1]], lower = attr(res, 'ci')[1], upper = attr(res, 'ci')[2], source = 'hhs',
                      ageasentered = '15-49', var = 'artcov_w1549', year =  svyyr)
    hhs[,loc := loc.x]

  }else{
    hhs = NULL
  }

  ##load in vr
  vr = NULL

  out <- rbind(specres, hhs, vr, fill = T)
  print(as.integer(x['V1'])/ nrow(fp_map))

  return(out)

}

compare_preg_prev <- function(x){
  spec_pjnz_fp = unlist(x[['spec_pjnz_fp']])
  hhs_dir_bio = unlist(x[['hhs_dir_bio']])
  hhs_dir_int = unlist(x[['hhs_dir_int']])
  program_fp = unlist(x[["program_fp"]])
  loc = unlist(x[["loc"]])
  country.x = loc
  ##pull spectrum results from pop_1.xlsx files, TODO: make this more generalizable
  if(!is.na(spec_pjnz_fp)){
    specres <- eppasm::read_hivproj_output(spec_pjnz_fp)
    country.x <- get_subnational_loc(spec_pjnz_fp)
    specres.x <- data.table(value = specres$hivpregwomen / specres$births, var = 'hiv_prev_preg', year = names(specres$births), source = 'spectrum', ageasentered = '15-49')
    specres <- rbind(specres.x,
                     data.table(value = specres$hivpregwomen, var = 'hiv_preg_women_count', year = names(specres$births), source = 'spectrum', ageasentered = '15-49'),
                     data.table(value = specres$births, var = 'all_births', year = names(specres$births), source = 'spectrum', ageasentered = '15-49'))

  }else{
    specres = NULL
  }

  ##pull in hhs
  if(!is.na(hhs_dir_bio) & hhs_dir_bio != 0){
    adultbio <- read.csv(hhs_dir_bio)
    adultint <- read.csv(hhs_dir_int)
    adult <- merge(adultbio, adultint, by = c('personid', 'gender', 'age', 'hivstatusfinal', 'householdid'), all.y = T)
    adult <- subset(adult,  gender %in% c(2, '2 ') & age %in% 15:49)
    svyyr <- as.integer(unique(adult$surveystyear)[1])
    if(length(svyyr) == 0){
      ##crude way to extract year if needed
      svyyr <- round(mean(as.integer(format(as.Date(adult$surveystdt, format="%Y-%m-%d"),"%Y"))))
    }


    ### Ensure that weight variables are converted to numeric type, and drop
    ### records with no weight
    wtname <- 'intwt'
    adult <- adult %>%
      filter(indstatus == 1) %>%
      mutate(across(contains(wtname), as.double))


    ### Create survey object, JK2
    # Recode analytic outcomes to 0/1
    vars <- c( 'hivstatusfinal', 'vls', 'arvstatus', 'delivered12months', 'pregnancystatus')
    svydata <- adult
    for(i in 1:length(vars)){
      varname <- vars[i]
      if(is.factor(svydata[,varname])) {
        svydata[,varname] <- as.numeric(levels(svydata[,varname]))[svydata[,varname]]
        # coerces factor variables to numeric before recoding
      }
      svydata[,varname][(svydata[,varname]==2)] <- 0
    }

    # Extract analytic variables, base weights and JK replicate weights
    # and create survey object,
    # specifying variance estimation method "JK" and JK coefficients=1

    svydata1 <- svrepdesign(
      variables=svydata[,vars],
      weights=svydata[,paste0(wtname,0)],
      repweights=svydata[,grep(wtname,names(svydata))][,-1],
      type="JKn", scale=1, rscales=1)


    ### Conduct analyses using survey weights
    svydata1 <- subset(svydata1,  (pregnancystatus == 1 | delivered12months == 1))
    res <- svyciprop(~I(hivstatusfinal==1),
                     design=svydata1,
                     method="mean",level=0.95,df=25)
    hhs <- data.table(value = res[[1]], lower = attr(res, 'ci')[1], upper = attr(res, 'ci')[2], source = 'hhs',
                      year = svyyr, ageasentered = '15-49', var = 'hiv_prev_preg')
  }else{
    hhs = NULL
  }



  ##pull in programmatic data
  if(!is.na(program_fp)){
    prgdat <- fread(program_fp)
    prgdat <- prgdat[country == country.x,]
    prgdat_all_ages <- copy(prgdat)
    if(nrow(prgdat) == 0){
      prgdat = NULL
    }else{
      prgdat <- dcast(prgdat, ageasentered + fiscal_year + country ~ variable, value.var = 'total')
      prgdat <- prgdat[,.(value = (Positive + knownstatus_init + knownstatus_onart) / (Positive + Negative + knownstatus_init + knownstatus_onart),
                          year = fiscal_year, source = 'PEPFAR', ageasentered, var= 'hiv_prev_preg')]

      prgdat_all_ages <- unique(prgdat_all_ages[,.(total = sum(total)), by = c('fiscal_year', 'variable', 'country')])
      prgdat_all_ages[,ageasentered := '15-49']
      prgdat_all_ages <- dcast(prgdat_all_ages, ageasentered + fiscal_year + country ~ variable, value.var = 'total')
      prgdat_all_ages <- prgdat_all_ages[,.(value = (Positive + knownstatus_init + knownstatus_onart) / (Positive + Negative + knownstatus_init + knownstatus_onart),
                                            year = fiscal_year, source = 'PEPFAR', ageasentered, var= 'hiv_prev_preg')]
      prgdat <- rbind(prgdat, prgdat_all_ages)
    }

  }else{
    prgdat = NULL
  }



  out <- rbind(specres, hhs, prgdat, fill = T)
  if(!is.na(spec_pjnz_fp)){
    out[,country := get_subnational_loc(spec_pjnz_fp)]

  }else{
    out[,country := loc]

  }
  print(as.integer(x['V1'])/ nrow(fp_map))

  return(out)

}

compare_pmtct_coverage <- function(x){

  spec_pjnz_fp = unlist(x[['spec_pjnz_fp']])
  hhs_dir_bio = unlist(x[['hhs_dir_bio']])
  hhs_dir_int = unlist(x[['hhs_dir_int']])
  program_fp = unlist(x[["program_fp"]])
  country.x = unlist(x[["loc"]])
  ##Pull in Spectrum
  ####Can't pull out # known to be HIV+ at ANC
  ##already on ART/ Option B+, this isn't exported from leapfrog, not sure of the best way to do this
  if(!is.na(spec_pjnz_fp)){
    spec_pmtct <- input_pmtct(pjnz = spec_pjnz_fp)
    if(!'pmtct_alreadyart_number' %in% rownames(spec_pmtct) ){
      specres <- eppasm::read_hivproj_output(spec_pjnz_fp)
      specres_hiv_preg_women <- specres$hivpregwomen

      #already on pmtct
      spec_onart <- spec_pmtct["pmtct_alreadyart_percent",] * specres_hiv_preg_women
      spec_onart_prop <- spec_pmtct["pmtct_alreadyart_percent",]

      ##starting art
      spec_initart_prop <-  spec_pmtct["pmtct_artbefore4weeks_percent",] +  spec_pmtct["pmtct_artafter4weeks_percent",]
      spec_initart <- spec_initart_prop * specres_hiv_preg_women

      ##total coverage
      spec_pmtct_prop <- colSums(spec_pmtct)
      spec_pmtct <- spec_pmtct_prop * specres_hiv_preg_women


      spec_pmtct_coverage <- data.table(rbind(data.table(value = spec_onart_prop, year = names(spec_onart_prop), var = 'onART prop', source  = 'spectrum'),
                                              data.table(value = spec_initart_prop, year = names(spec_initart_prop), var = 'startART prop', source  = 'spectrum'),
                                              data.table(value = spec_pmtct_prop, year = names(spec_pmtct_prop), var = 'PMTCT prop', source  = 'spectrum'),
                                              data.table(value = spec_onart, year = names(spec_onart), var = 'onART num', source  = 'spectrum'),
                                              data.table(value = spec_initart, year = names(spec_initart), var = 'startART num', source  = 'spectrum'),
                                              data.table(value = spec_pmtct, year = names(spec_pmtct), var = 'PMTCT num', source  = 'spectrum'),
                                              data.table(value = specres_hiv_preg_women, year = names(spec_pmtct), var = 'preg women', source  = 'spectrum')))
      spec_pmtct_coverage$value <- as.numeric(spec_pmtct_coverage$value)
      spec_pmtct_coverage[,ageasentered := '15-49']

    }else{
      specres <- eppasm::read_hivproj_output(spec_pjnz_fp)
      #country.x <- get_subnational_loc(spec_pjnz_fp)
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

      spec_pmtct_coverage <- data.table(rbind(data.table(value = spec_onart_prop, year = names(spec_onart_prop), var = 'onART prop', source  = 'spectrum'),
                                              data.table(value = spec_initart_prop, year = names(spec_initart_prop), var = 'startART prop', source  = 'spectrum'),
                                              data.table(value = spec_pmtct_prop, year = names(spec_pmtct_prop), var = 'PMTCT prop', source  = 'spectrum'),
                                              data.table(value = spec_onart, year = names(spec_onart), var = 'onART num', source  = 'spectrum'),
                                              data.table(value = spec_initart, year = names(spec_initart), var = 'startART num', source  = 'spectrum'),
                                              data.table(value = spec_pmtct, year = names(spec_pmtct), var = 'PMTCT num', source  = 'spectrum'),
                                              data.table(value = specres_hiv_preg_women, year = names(spec_pmtct), var = 'preg women', source  = 'spectrum')))
      spec_pmtct_coverage$value <- as.numeric(spec_pmtct_coverage$value)
      spec_pmtct_coverage[,ageasentered := '15-49']
    }
  }else{
    spec_pmtct_coverage = NULL
  }


  #
  ##Pull in hhs interview
  if(!is.na(hhs_dir_int) & hhs_dir_int != '0'){
    if(file.exists(hhs_dir_int)){
      adult <- read.csv(hhs_dir_int)
      adult <- subset(adult,  gender %in% c(2, '2 ') & age %in% 15:49)
      svyyr <- as.integer(unique(adult$surveystyear)[1])


      ### Ensure that weight variables are converted to numeric type, and drop
      ### records with no weight
      wtname <- 'intwt'
      adult <- adult %>%
        filter(indstatus == 1) %>%
        mutate(across(contains(wtname), as.double))


      ### Create survey object, JK2
      # Recode analytic outcomes to 0/1
      vars <- c( 'hivstatusfinal', 'delivered12months', 'arvspregnancydetail', 'known_hiv_status')
      svydata <- adult
      for(i in 1:length(vars)){
        varname <- vars[i]
        if(is.factor(svydata[,varname])) {
          svydata[,varname] <- as.numeric(levels(svydata[,varname]))[svydata[,varname]]
          # coerces factor variables to numeric before recoding
        }
      }

      # Extract analytic variables, base weights and JK replicate weights
      # and create survey object,
      # specifying variance estimation method "JK" and JK coefficients=1

      svydata1 <- svrepdesign(
        variables=svydata[,vars],
        weights=svydata[,paste0(wtname,0)],
        repweights=svydata[,grep(wtname,names(svydata))][,-1],
        type="JKn", scale=1, rscales=1)


      ### Conduct analyses using survey weights
      svydata1 <- subset(svydata1, known_hiv_status == '1 ' & delivered12months == 1  & arvspregnancydetail != 99)
      if(nrow(svydata1$variables) == 0){
        hhs <- rbind(data.table(value = NA, lower = NA, upper = NA,  var = 'onART prop'),
                     data.table(value = NA, lower = NA, upper = NA, var = 'startART prop'),
                     data.table(value = NA, lower = NA, upper = NA, var = 'PMTCT prop'))
        hhs[,source := 'hhs']
        hhs[,ageasentered := '15-49']
        hhs[,year := svyyr]

      }else{
        res_before <- svyciprop(~I(arvspregnancydetail == 1),
                                design=svydata1,
                                method="mean",level=0.95,df=25)
        res_after <- svyciprop(~I(arvspregnancydetail == 2),
                               design=svydata1,
                               method="mean",level=0.95,df=25)
        res_pmtct <- svyciprop(~I(arvspregnancydetail %in% c(1,2)),
                               design=svydata1,
                               method="mean",level=0.95,df=25)

        hhs <- rbind(data.table(value = res_before[[1]], lower = attr(res_before, 'ci')[1], upper = attr(res_before, 'ci')[2],  var = 'onART prop'),
                     data.table(value = res_after[[1]], lower = attr(res_after, 'ci')[1], upper = attr(res_after, 'ci')[2], var = 'startART prop'),
                     data.table(value = res_pmtct[[1]], lower = attr(res_pmtct, 'ci')[1], upper = attr(res_pmtct, 'ci')[2], var = 'PMTCT prop'))
        hhs[,source := 'hhs']
        hhs[,ageasentered := '15-49']
        hhs[,year := svyyr]
      }

    }else{
      hhs =NULL
    }

  }else{
    hhs <- NULL
  }


  ##Pull in programmatic data
  ### This might not be the correct comparison
  if(!is.na(program_fp)){
    pep <-fread(program_fp)
    pep <- dcast(pep, ageasentered + fiscal_year + country ~ variable, value.var = 'total')
    pep_all_ages <- copy(pep)
    pep[,onARTprop := knownstatus_onart / (knownstatus_init + knownstatus_onart + newlydx_initart)]
    pep[,startARTprop := (knownstatus_init + newlydx_initart) / (knownstatus_init + knownstatus_onart + newlydx_initart)]
    pep <- pep[,.(ageasentered, year = fiscal_year, country, onARTprop, startARTprop)]
    pep <- melt(pep, id.vars = c('ageasentered', 'year', 'country'))
    setnames(pep, 'variable', 'var')
    pep <- data.table(pep)
    pep <- pep[country == country.x, ]
    pep[var == 'onARTprop', var := "onART prop"]
    pep[var == 'startARTprop', var := "startART prop"]
    pep[,source := 'PEPFAR']

    pep_all_ages[,knownstatus_onart:= sum(knownstatus_onart), by = c('fiscal_year', 'country')]
    pep_all_ages[,knownstatus_init:= sum(knownstatus_init), by = c('fiscal_year', 'country')]
    pep_all_ages[,newlydx_initart:= sum(newlydx_initart), by = c('fiscal_year', 'country')]
    pep_all_ages <- unique(pep_all_ages[,.(fiscal_year, country, knownstatus_init, knownstatus_onart, newlydx_initart)])
    pep_all_ages[,onARTprop := knownstatus_onart / (knownstatus_init + knownstatus_onart + newlydx_initart)]
    pep_all_ages[,startARTprop := (knownstatus_init + newlydx_initart) / (knownstatus_init + knownstatus_onart + newlydx_initart)]
    pep_all_ages <- pep_all_ages[,.(ageasentered = '15-49', year = fiscal_year, country, onARTprop, startARTprop)]
    pep_all_ages <- melt(pep_all_ages, id.vars = c('ageasentered', 'year', 'country'))
    setnames(pep_all_ages, 'variable', 'var')
    pep_all_ages =data.table(pep_all_ages)
    pep_all_ages <- pep_all_ages[country == country.x, ]
    pep_all_ages[var == 'onARTprop', var := "onART prop"]
    pep_all_ages[var == 'startARTprop', var := "startART prop"]
    pep_all_ages[,source := 'PEPFAR']
    pep <- rbind(pep_all_ages, pep, fill = T)

  }else{
    pep = NULL
  }


  print(as.integer(x['V1'])/ nrow(fp_map))


  out <- data.table(rbind(spec_pmtct_coverage, hhs, pep, fill = T))
  if(nrow(out) == 0){
    return(out)
  }else{
    out = data.table(out)
    out[,country := country.x]

    return(out)
  }

}

format_pmtct <- function(pjnz){
  pmtct_arv <- dp_read_pmtct(pjnz)

  ## remove all totals
  pmtct_arv <- pmtct_arv %>% data.frame() %>% filter(!row_number() %in% which(rownames(pmtct_arv) %in% c('pmtct_noprophylaxis_percent', 'pmtct_total_number',
                                                                                                         'pmtct_postnatal_noprophylaxis_percent', 'pmtct_postnatal_total_number',
                                                                                                         'pmtct_postnatal_total_number')))
  ##separate out dropouts
  pmtct_dropout <- pmtct_arv %>% data.frame() %>% filter(row_number() %in% grep(pattern = 'dropout', rownames(pmtct_arv))) / 100
  pmtct_arv <- pmtct_arv %>% data.frame() %>% filter(!row_number() %in% grep(pattern = 'dropout', rownames(pmtct_arv)))

  ## take out postnatal
  pmtct_arv_postnatal <- pmtct_arv %>% data.frame() %>% filter(row_number() %in% grep(pattern = 'postnatal', rownames(pmtct_arv)))
  pmtct_arv<- pmtct_arv %>% data.frame() %>% filter(!row_number() %in% grep(pattern = 'postnatal', rownames(pmtct_arv)))


  ## number v percents
  pmtct_arv_number <- pmtct_arv %>% data.frame() %>% filter(row_number() %in% grep(pattern = 'number', rownames(pmtct_arv)))
  pmtct_arv_percent <- pmtct_arv %>% data.frame() %>% filter(row_number() %in% grep(pattern = 'percent', rownames(pmtct_arv)))

  pmtct_val <- pmtct_arv_number
  need_pmtct <- SpectrumUtils::dp.output.pmtct.need(eppasm::read_dp(pjnz))
  pmtct_arv_percent <- data.table(pmtct_arv_percent )
  pmtct_arv_percent[,type := rownames(pmtct_arv_number)]
  x <- data.table(reshape2::melt(pmtct_arv_percent, id.vars = 'type'))
  x[,value:= value / 100]
  x <- merge(x, data.table(variable = paste0('X', 1970:(1970+ncol(pmtct_arv_number) -1)),
                           births = unlist(need_pmtct)), by = 'variable')
  x[,value := value * births]
  x <- dcast(x[,.(variable, type, value)], type ~ variable, value.var = 'value')
  x$type <- factor(x$type, levels = rownames(pmtct_arv_number))
  x <- x[order(type),]
  rownames(x) <- x$type
  x <- data.table(x)
  x[,type := NULL]
  x <- data.frame(x)
  rownames(x) <- rownames(pmtct_arv_number)
  pmtct_val[,which(colSums(pmtct_arv_number, na.rm = T) == 0)] <- x[,which(colSums(pmtct_arv_number, na.rm = T) == 0)]


  pmtct_number <- T


  list(pmtct_value = pmtct_val,
       pmtct_number = pmtct_number,
       dropout = pmtct_dropout,
       postnatal = pmtct_arv_postnatal)
}


input_pmtct <- function(pjnz){
  pmtct <- format_pmtct(pjnz)$pmtct_value
  out <- array(data = NA, dim = c(nrow(pmtct), ncol(pmtct)), dimnames = list(type = rownames(pmtct), year = 1970:(1969 + ncol(pmtct))))
  out[] <- unlist(pmtct)
  out[is.na(out)] <- 0

  return(out)
}

read_dp <- function(pjnz) {

  stopifnot(grepl("\\.(pjnz|zip)$", pjnz, ignore.case = TRUE))

  dpfile <- grep("\\.DP$", unzip(pjnz, list = TRUE)$Name, value = TRUE)
  stopifnot(length(dpfile) == 1)

  dp <- read.csv(unz(pjnz, dpfile), as.is = TRUE)
  class(dp) <- c(class(dp), "spectrum_dp")

  dp
}

get_dp_data <- function(dp_pjnz) {

  if (inherits(dp_pjnz, "spectrum_dp")) {
    dp_pjnz
  } else if (is.character(dp_pjnz) && file.exists(dp_pjnz)) {
    read_dp(dp_pjnz)
  } else {
    stop("Valid input not found. Provide path to PJNZ file.")
  }

}

exists_dptag <- function(dp, tag, tagcol = 1) {

  stopifnot(inherits(dp, "spectrum_dp"))
  stopifnot(is.character(tag))

  tag %in% dp[, tagcol]
}

dpsub <- function(dp, tag, rows, cols, tagcol = 1) {

  stopifnot(inherits(dp, "spectrum_dp"))
  stopifnot(is.character(tag))
  all.equal(rows, as.integer(rows))
  all.equal(cols, as.integer(cols))

  dp[which(dp[, tagcol] == tag) + rows, cols]
}

get_dp_years <- function(dp) {
  yr_start <- as.integer(dpsub(dp, "<FirstYear MV2>", 2, 4))
  yr_end <- as.integer(dpsub(dp, "<FinalYear MV2>", 2, 4))

  proj_years <- yr_start:yr_end
  time_data_idx <- 4 + 1:length(proj_years) - 1

  list(proj_years = proj_years,
       time_data_idx = time_data_idx)
}

dp_read_pmtct <- function(dp) {

  dp <- get_dp_data(dp)
  dpy <- get_dp_years(dp)

  pmtct_indicators <- c("pmtct_noprophylaxis_percent",
                        "pmtct_singledosenvp_number",
                        "pmtct_singledosenvp_percent",
                        "pmtct_dualarv_number",
                        "pmtct_dualarv_percent",
                        "pmtct_optiona_number",
                        "pmtct_optiona_percent",
                        "pmtct_optionb_number",
                        "pmtct_optionb_percent",
                        "pmtct_alreadyart_number",
                        "pmtct_alreadyart_percent",
                        "pmtct_artbefore4weeks_number",
                        "pmtct_artbefore4weeks_percent",
                        "pmtct_artafter4weeks_number",
                        "pmtct_artafter4weeks_percent",
                        "pmtct_total_number",
                        "pmtct_postnatal_noprophylaxis_percent",
                        "pmtct_postnatal_optiona_number",
                        "pmtct_postnatal_optiona_percent",
                        "pmtct_postnatal_optionb_number",
                        "pmtct_postnatal_optionb_percent",
                        "pmtct_postnatal_total_number",
                        "pmtct_postnatal_monthlydropout_optiona",
                        "pmtct_postnatal_monthlydropout_optionb",
                        "pmtct_postnatal_monthlydropout_art0to12months",
                        "pmtct_postnatal_monthlydropout_art12plusmonths")


  ## Note: these values start 1 column later than other arrays in the .DP file
  ## If value is 0, interpret as not entered (NA)

  if (exists_dptag(dp, "<ARVRegimen MV3>")) {
    pmtct_arv <- dpsub(dp, "<ARVRegimen MV3>", 2:27, dpy$time_data_idx + 1L)
    pmtct_arv <- sapply(pmtct_arv, as.numeric)
    dimnames(pmtct_arv) <- list(indicator = pmtct_indicators, year = dpy$proj_years)
  } else {
    stop("PMTCT ARV tag not recognized. Function probably needs update for this .DP file.")
  }

  pmtct_arv[pmtct_arv == 0.0] <- NA_real_

  pmtct_arv
}

get_subnational_loc <- function(pjnz){
  pjn <- data.table(read_pjn(pjnz))
  subnat <- pjn[which(pjn$Tag == '<Projection Parameters - Subnational Region Name2>' )+ 2, Data]
  if(is.na(subnat)){
    return(eppasm::read_country(pjnz))
  }else{
    return(paste0(eppasm::read_country(pjnz), ', ', subnat))
  }
}

get_preg_prev_age_structure <- function(x){
  spec_pjnz_fp = unlist(x['spec_pjnz_fp'])
  spec_pop1_fp = unlist(x['spec_pop1_fp'])

  prev <- eppasm::read_pop1(spec_pop1_fp, country = 'x')
  prev <- data.table(prev)
  prev <- prev[sex == 'Female' & age %in% c(15:49),]

  ##aggregate to 5 year age groups
  prev[,age := as.integer(floor(age / 5) * 5)]
  prev <- prev[,.(pop = sum(pop)),by = c('cd4', 'artdur', 'age', 'year')]

  ###move to the end of the year time point
  prev[,year_shift := shift(pop), by = c('cd4', 'artdur', 'age')]
  prev[,pop_mean := 0.5 * (pop + year_shift)]
  prev <- prev[,.(year = year - 1, cd4, artdur, age, pop_mean)]

  prev_no_art <- prev[cd4 %in% c(2:8) & artdur == 2,]
  prev_no_art[,cd4 := cd4 - 1]

  prev_art <- prev[artdur %in% 6:8,]
  prev_art[,cd4 := cd4 - 1]
  prev_art <- prev_art[!is.na(pop_mean)]

  ##get frr
  projp <- eppasm::read_hivproj_param(spec_pjnz_fp)
  demp <- eppasm::read_specdp_demog_param(spec_pjnz_fp)
  asfr <- sweep(demp$asfr, 2, demp$tfr / colSums(demp$asfr), "*")
  asfr <- data.table(melt(asfr))
  asfr <- asfr[age %in% seq(15,45, by = 5)]
  tfr <- demp$tfr
  tfr <- data.table(year = names(tfr), melt(tfr))
  fert = list(projp$fert_rat, projp$cd4fert_rat, projp$frr_art6mos, projp$frr_scalar)
  fert_age_noart <- data.table(melt(fert[[1]]))
  fert_cd4 <- data.table(cd4 = 1:7, cd4 = melt(fert[[2]]))
  fert_art <- data.table(age = seq(15,45, by = 5),art = melt(fert[[3]]))


  births_by_age <- data.table(expand.grid(list(year = 2000:2020, age = seq(15,45, by = 5), hiv_births = 0, non_hiv_births = 0)))
  for(yr in 2000:2020){

    asfr_sum = sum(asfr[year == yr, value])

    for(age.x in unique(prev$age)){

      HIVcurr = sum(prev[age == age.x & artdur == 2 & year == yr,pop_mean])
      HIVneg = sum(prev[age == age.x & artdur == 1 & year == yr,pop_mean])
      prev.x = HIVcurr / HIVneg
      df <- 0
      for(cd4.x in 1:7){
        df = df + fert[[4]]  * fert_age_noart[year == yr & agegr == age.x, value] * fert_cd4[cd4 == cd4.x, cd4.value] * prev_no_art[cd4 == cd4.x & age == age.x & year == yr, pop_mean]
        if(length(prev_art[cd4 == cd4.x & age == age.x & year == yr & artdur == 6, pop_mean]) > 0){
          df = df + fert[[4]]  * fert_age_noart[year == yr & agegr == age.x, value] * fert_cd4[cd4 == cd4.x, cd4.value] * prev_art[cd4 == cd4.x & age == age.x & year == yr & artdur == 6, pop_mean]
        }
        for(artdur.x in 7:8){
          if(length(prev_art[cd4 == cd4.x & age == age.x & year == yr & artdur == artdur.x, pop_mean]) > 0){
            df = df + fert[[4]]  * fert_art[age == age.x, art.value]  * prev_art[cd4 == cd4.x & age == age.x & year == yr & artdur == artdur.x, pop_mean]
          }
        }
      }
      df = df / HIVcurr
      birthsCurrAge = HIVcurr * tfr[year == yr, value] * df / (df * prev.x + 1 - prev.x) *  asfr[age == age.x & year == yr,value] / asfr_sum ;
      birthsCurrAge_neg = HIVneg * tfr[year == yr, value] *  asfr[age == age.x & year == yr,value] / asfr_sum ;

      births_by_age[year == yr  & age == age.x, hiv_births :=birthsCurrAge]
      births_by_age[year == yr  & age == age.x, non_hiv_births :=birthsCurrAge_neg]

    }
  }

  births_by_age[,hiv_birth_prev := hiv_births / sum(hiv_births), by = c('year')]
  births_by_age[,non_hiv_birth_prev := non_hiv_births / sum(non_hiv_births), by = c('year')]

  births_by_age[,country := eppasm::read_country(spec_pjnz_fp)]

  return(births_by_age)

}

compare_anc_attendance <- function(x){
  spec_pjnz_fp = unlist(x['spec_pjnz_fp'])
  hhs_dir_bio = unlist(x['hhs_dir_bio'])
  program_fp = unlist(x["program_fp"])

  ##spectrum: not sure how to pull in those hiv testing bits
  specres <- NULL
  country = eppasm::read_country(spec_pjnz_fp)

  ##pull in hhs
  if(!is.na(hhs_dir_bio)){
    adultbio <- read.csv(hhs_dir_bio)
    adultint <- read.csv(hhs_dir_int)
    adult <- merge(adultbio, adultint, by = c('personid', 'gender', 'age', 'hivstatusfinal', 'householdid'), all.y = T)
    adult <- subset(adult,  gender %in% c(2, '2 ') & age %in% 15:49)
    svyyr <- as.integer(unique(adult$surveystyear)[1])

    ### Ensure that weight variables are converted to numeric type, and drop
    ### records with no weight
    wtname <- 'intwt'
    adult <- adult %>%
      filter(indstatus == 1) %>%
      mutate(across(contains(wtname), as.double))


    ### Create survey object, JK2
    # Recode analytic outcomes to 0/1
    vars <- c( 'hivstatusfinal', 'delivered12months', 'prgcare')
    svydata <- adult
    for(i in 1:length(vars)){
      varname <- vars[i]
      if(is.factor(svydata[,varname])) {
        svydata[,varname] <- as.numeric(levels(svydata[,varname]))[svydata[,varname]]
        # coerces factor variables to numeric before recoding
      }
      svydata[,varname][(svydata[,varname]==2)] <- 0
    }

    # Extract analytic variables, base weights and JK replicate weights
    # and create survey object,
    # specifying variance estimation method "JK" and JK coefficients=1

    svydata1 <- svrepdesign(
      variables=svydata[,vars],
      weights=svydata[,paste0(wtname,0)],
      repweights=svydata[,grep(wtname,names(svydata))][,-1],
      type="JKn", scale=1, rscales=1)


    ### Conduct analyses using survey weights
    svydata1 <- subset(svydata1, hivstatusfinal == 1 & delivered12months == 1 & prgcare %in% c('1 ', '2 '))
    res <- svyciprop(~I(prgcare == '1 '),
                     design=svydata1,
                     method="mean",level=0.95,df=25)
    hhs <- data.table(value = res[[1]], lower = attr(res, 'ci')[1], upper = attr(res, 'ci')[2], year = svyyr,
                      var = 'anc_attendance', ageasentered = '15-49',
                      source = 'hhs', loc = country)
  }else{
    hhs = NULL
  }


  ##pull in programmatic data
  if(!is.na(program_fp)){
    prgdat <- fread(program_fp)
    ###Not sure how to pull out the number of women who received a test
    prgdat <- NULL

  }else{
    prgdat = NULL
  }

  out <- rbind(specres, hhs, prgdat, fill = T)
  return(out)

}

format_pmtct_wca <- function(pjnz){
  pmtct_arv <- dp_read_pmtct(pjnz)

  ## remove all totals
  pmtct_arv <- pmtct_arv %>% data.frame() %>% filter(!row_number() %in% which(rownames(pmtct_arv) %in% c('pmtct_noprophylaxis_percent', 'pmtct_total_number',
                                                                                                         'pmtct_postnatal_noprophylaxis_percent', 'pmtct_postnatal_total_number',
                                                                                                         'pmtct_postnatal_total_number')))
  ##separate out dropouts
  pmtct_dropout <- pmtct_arv %>% data.frame() %>% filter(row_number() %in% grep(pattern = 'dropout', rownames(pmtct_arv))) / 100
  pmtct_arv <- pmtct_arv %>% data.frame() %>% filter(!row_number() %in% grep(pattern = 'dropout', rownames(pmtct_arv)))

  ## take out postnatal
  pmtct_arv_postnatal <- pmtct_arv %>% data.frame() %>% filter(row_number() %in% grep(pattern = 'postnatal', rownames(pmtct_arv)))
  pmtct_arv<- pmtct_arv %>% data.frame() %>% filter(!row_number() %in% grep(pattern = 'postnatal', rownames(pmtct_arv)))


  ## number v percents
  pmtct_arv_number <- pmtct_arv %>% data.frame() %>% filter(row_number() %in% grep(pattern = 'number', rownames(pmtct_arv)))
  pmtct_arv_percent <- pmtct_arv %>% data.frame() %>% filter(row_number() %in% grep(pattern = 'percent', rownames(pmtct_arv)))

  pmtct_val <- pmtct_arv_number
  need_pmtct <- SpectrumUtils::dp.output.pmtct.need(eppasm::read_dp(pjnz))
  pmtct_arv_percent <- data.table(pmtct_arv_percent )
  pmtct_arv_percent[,type := rownames(pmtct_arv_number)]
  x <- data.table(reshape2::melt(pmtct_arv_percent, id.vars = 'type'))
  x[,value:= value / 100]
  x <- merge(x, data.table(variable = paste0('X', 1970:(1970+ncol(pmtct_arv_number) -1)),
                           births = unlist(need_pmtct)), by = 'variable')
  x[,value := value * births]
  x <- dcast(x[,.(variable, type, value)], type ~ variable, value.var = 'value')
  x$type <- factor(x$type, levels = rownames(pmtct_arv_number))
  x <- x[order(type),]
  rownames(x) <- x$type
  x <- data.table(x)
  x[,type := NULL]
  x <- data.frame(x)
  rownames(x) <- rownames(pmtct_arv_number)
  pmtct_val[,which(colSums(pmtct_arv_number, na.rm = T) == 0)] <- x[,which(colSums(pmtct_arv_number, na.rm = T) == 0)]


  pmtct_number <- T


  list(pmtct_value = pmtct_val,
       pmtct_number = pmtct_number,
       dropout = pmtct_dropout,
       postnatal = pmtct_arv_postnatal)
}

dp_read_incidence_option <- function(dp) {
  if(is.na(dp)){return(NA)}
  dp <- leapfrog:::get_dp_data(dp)
  if (leapfrog:::exists_dptag(dp, "<IncidenceOptions MV>") ) {
    incidence_model_int <- as.integer(leapfrog:::dpsub(dp, "<IncidenceOptions MV>", 2, 4))
    if(incidence_model_int == 1 & leapfrog:::dpsub(dp, "<EpidemicTypeFromEPP MV>", 2, 4) == 'GENERALIZED'){
      incidence_model_int = 6
    }
  } else {
    stop("<IncidenceOptions MV> tag not found. Function probably needs update for this .DP file.")
  }

  aim_incidence_options <- c("Direct incidence input" = 0,
                             "EPP, concentrated" = 1,
                             "AEM" = 2,
                             "CSAVR" = 3,
                             "Fit to mortality data" = 4,
                             "ECDC" = 5,
                             'EPP, generalized' = 6)

  names(aim_incidence_options)[match(incidence_model_int, aim_incidence_options)]
}
