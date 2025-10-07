## ---------------------------
##
## Script name: 02_figures.R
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
#library(ggpattern)
library(egg)
library(ragg)
library(stringr)
library(data.table)


#####FIGURE 2
fig2 <- readRDS('./data/plotting_data/figure2.RDS')
ratio <- fig2$ratio
bfa <- fig2$bfa
out <- fig2$out
png('./figures/figure 2.png', width = 6.27, height = 8.95, res = 300, units = 'in')
ggplot(data = ratio[year ==2022], aes(x  = ratio)) +
  geom_density(aes(x = ratio))  +
  facet_grid(short_lab~met, scales = 'free') + theme_bw() +
  #geom_vline(data = ratio,aes( xintercept = log(median))) +
  geom_vline(data = ratio,aes( xintercept = log(1)), col = 'grey') +
  geom_vline(data = ratio, aes(xintercept = log(region_ratio_lower)), col = 'red',  lty = 2) +
  geom_vline(data = ratio, aes(xintercept = log(region_ratio_upper)), col = 'red',  lty = 2) +
  theme_bw(base_size = 11) +
  geom_text(data = out[full_lab == T] , aes(label = paste0('Locations\noutside\nrange:\n', N.x, '/', N.y, ' (', prop, ')'), x = Inf, y = Inf), hjust = 1.1,  vjust = 1.1, size = 2.7) +
  geom_text(data = out[full_lab == F] , aes(label = paste0( N.x, '/', N.y, ' (', prop, ')'), x = Inf, y = Inf), hjust = 1.1,  vjust = 1.9, size = 2.7) +
  geom_point(data = ratio[year == 2022], aes(x = ratio, y = 0), alpha = 0.3) +
  geom_point(data =bfa[year == 2022], aes(x = ratio, y = 0), col = 'deepskyblue', size = 2) +
  ggrepel::geom_text_repel(data =bfa[year == 2022 & met != 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y'], aes(x = ratio, y = 0, label = 'Burkina\nFaso'),  col = 'deepskyblue', fontface = 'bold', size = 2.7, min.segment.length = unit(0, 'lines'), nudge_x = 1, nudge_y = 0.3) +
  ggrepel::geom_text_repel(data =bfa[year == 2022 & met == 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y'], aes(x = ratio, y = 0, label = 'Burkina\nFaso'),  col = 'deepskyblue',  fontface = 'bold',  size = 2.7,  min.segment.length = unit(0, 'lines'), nudge_x = -0.5, nudge_y = 0.3) +
  scale_x_continuous(labels = c(0.05, 0.25, 0.5, 0.75, 1, 0.25, 1.5, 2, 5, 10) , breaks =  log(c(0.05, 0.25, 0.5, 0.75, 1, 0.25, 1.5, 2, 5, 10)), limits = log(c(0.25,5.1))) +
  theme( legend.position = 'bottom',
         strip.text.x = element_text(size = rel(.95)),
         strip.text.y = element_text(size = rel(1.15)),
         axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1.1),
         axis.text.y = element_blank(), axis.ticks.y= element_blank(),
         plot.subtitle = element_text(size = rel(0.8)),
         panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
  labs( x = 'Ratio (log-scale)', y = 'Density', subtitle = 'Dotted red lines represent +/- 25% of the regional mean')
dev.off()


#####FIGURE 3
fig3 <- readRDS('./data/plotting_data/figure3.RDS')
trt <- fig3$trt
order <- fig3$order
png('./figures/figure 3.png', units = 'in', width = 6.3, height = 9, res = 300)
ggplot(trt[!is.na(line_color)], aes(reorder(loc, (diff)), value * 100)) +
  geom_line(aes(col = line_color), lwd = 1.1) +
  facet_wrap(~Region, labeller =  label_wrap_gen(), scales = 'free', nrow = 4) + theme_bw(base_size = 11) +
  geom_text(data = trt[flag== T & loc %in% c('Kuwait', 'Luxembourg'),],
            aes(y = 140, label = paste0('PVT coverage: ', round(lab * 100),'%'), col = line_color), hjust = 1.1, fontface = 'bold' ,size = 3, show.legend = F) +
  scale_shape_manual(values = c(15, 19)) +
  labs(x = NULL, y = 'Coverage (%), 2022', shape = 'Coverage type', col = 'Direction') +
  theme(strip.text.x = element_text(size = rel(1.2)),
        legend.text = element_text(size = rel(1)),
        legend.title = element_text(size = rel(1)),
        panel.grid.major.x = element_blank() ,
        axis.text.y= element_text(size =  rel(1.2)),
        axis.title.y = element_text(size = rel(1.2)),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = 'top', legend.box="vertical",
        legend.margin = margin(0,0,0,0),
        legend.box.margin=margin(-3,-3,-3,-3)) +
  geom_segment(data = order[loc == 'Kuwait'], aes(x = 'Kuwait', y = 0.82456 * 100, xend = 'Kuwait', yend = 150, col = line_color),
               arrow = arrow(length = unit(0.3, "cm"), type = 'open'),  lwd = 1.1, show.legend = F) +
  geom_segment(data = order[loc != 'Kuwait'], aes(x = 'Luxembourg', y = 0.86481 * 100, xend = 'Luxembourg', yend = 150, col = line_color),
               arrow = arrow(length = unit(0.3, "cm"), type = 'open'),  lwd = 1.1, show.legend = F) +
  geom_point(data = trt[variable != 'PVT >120%',], aes(shape = as.factor(variable)), size = 1.8) + ylim(0,150) +
  geom_hline(yintercept = 100)

dev.off()



#####FIGURE 4
fig4 <- readRDS('./data/plotting_data/figure4.RDS')
trt <- fig4$trt
art_old <- fig4$art_old
setwd('C:/Users/mwalters/Documents/Papers/cov_ratios_triangulation/figures/submitted/')
png('./figures/figure 4.png', units = 'in', width = 6.3, height = 4, res = 300)
ggplot() +
  geom_bar(data = trt[year > 1999 & year < 2022 & modelled == F], aes(year, cov * 100, fill = `PVT regimen`), position = 'stack', stat = 'identity') +
  geom_bar(data = trt[year > 1999 & year < 2022 & modelled == T & version == 'Adjusted PVT input'], aes(year, cov * 100 , fill = `PVT regimen`),  color = 'black',position = 'stack', stat = 'identity', lwd = 1, show.legend = F) +
  geom_line(data = art_old[year > 1999 & year < 2022], aes(year, art * 100 , group = 1), lwd = 1.1) + theme_bw(base_size = 11)  +
  geom_hline(yintercept = 100) +
  labs(y = 'Coverage (%)', x = '',
       caption = 'Black line is ART coverage women 15-49y')+
  facet_wrap(~version, nrow = 1) +
  scale_fill_discrete(labels = function(x) str_wrap(x, width = 20), breaks = c('Single dose nevirapine', 'Dual ARV', 'Option A - maternal', 'Option B - triple prophylaxis from 14 weeks',
                                                                               'Option B+: ART started before current pregnancy',
                                                                               'Option B+: ART started during current pregnancy > 4 weeks before delivery',
                                                                               'Option B+: ART started during current pregnancy < 4 weeks before delivery')) +
  guides(fill = guide_legend(title.position = 'top', byrow = T)) +
  theme(strip.text.x = element_text(size = rel(1.2)),
        axis.text.x = element_text(vjust = 1.1, size = rel(1.1)),
        axis.text.y = element_text(size = rel(1.1)),
        axis.title = element_text(size = rel(1)),
        legend.title = element_text(size = rel(0.9)))
dev.off()



################################################################################
##Appendix
################################################################################
appendix_dir <- './figures/appendix/'

mv <- readRDS('./data/plotting_data/appendix_prevalence_survey_data.RDS')
png(paste0(appendix_dir, 'prevalence_survey.png'), units = 'in', width = 4, height = 4, res = 300)
ggplot(data=  mv[met == 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y'])  +
  geom_hline(yintercept = 1) +
  labs(title = 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y') +
  geom_dotplot(data = mv[met == 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y'], aes(source, ratio, fill = source, color = source),
               binaxis='y', stackdir='center',binwidth = 1/50,
               stackratio=1.5, dotsize= 1) +
  guides(fill = 'none', color = 'none') +
  geom_boxplot(data = mv[met == 'HIV prevalence pregnant women :\nHIV prevalence women 15-49y'], aes(source, ratio), fill = NA, outlier.shape = NA) +
  labs(x = '', y = 'Ratio') + theme_bw(base_size = 11) +
  theme(strip.text.x = element_text(size = rel(1)))
dev.off()

trt_ratio <- readRDS('./data/plotting_data/appendix_laf_art_ratio.RDS')
png(paste0(appendix_dir, 'laf_art_ratio.png'), units = 'in', width = 8, height = 8, res = 900)
ggplot(trt_ratio[!is.na(ratio) &  !is.infinite(ratio) & var == 'Local adjustment factor' & loc != 'Sierra Leone' & year == 2021], aes(value, (ratio))) +
  geom_point(size = 2) + xlim(0,2) +
  facet_wrap( ~ Region, labeller =  label_wrap_gen(), scales = 'free_y') +
  theme_bw(base_size = 15) + theme(strip.text.x = element_text(size = rel(0.8))) +
  labs(x = 'Local adjustment factor', y = 'ART ratio')
dev.off()

pmtct_ratio <- readRDS('./data/plotting_data/appendix_laf_art_at_delivery_ratio.RDS')
png(paste0(appendix_dir, 'laf_art_at_delivery_ratio.png'), units = 'in', width = 8, height = 8, res = 900)
ggplot(pmtct_ratio[!is.na(ratio) &  !is.infinite(ratio) & var == 'laf' & loc != 'Sierra Leone' & year == 2021], aes(value, (ratio))) +
  geom_point(size = 2) + xlim(0,2) +
  facet_wrap( ~ Region, labeller =  label_wrap_gen(), scales = 'free_y') +
  theme_bw(base_size = 15) + theme(strip.text.x = element_text(size = rel(0.8))) +
  labs(x = 'Local adjustment factor', y = 'ART at delivery ratio')
dev.off()
