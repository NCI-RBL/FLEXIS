RNAs in Extracellular Vesicles
================
Wilfried Guiblet
2024-11-21

Load Libraries

# I. FLEXIs

## I.1 Global GCcontent and Minimum Free Energy

``` bash

# Create negative control - random introns shorter than 200 bp
awk '{if ($3-$2 <=200) print $0}' references/mm10.GENCODE_VM23.UCSC.introns.bed > references/mm10.GENCODE_VM23.UCSC.introns200bp.bed
shuf -n 1000 references/mm10.GENCODE_VM23.UCSC.introns200bp.bed > inputs/mm10.GENCODE_VM23.UCSC.introns200bp.subset.bed


# Get sequence of introns
python scripts/FormatFLEXIs.py inputs/FLEXI_up_EVs.tsv inputs/FLEXI_up_EVs.bed
python scripts/FormatFLEXIs.py inputs/FLEXI_up_cells.tsv inputs/FLEXI_up_cells.bed

bedtools getfasta -s -fi references/mm10.fa -bed inputs/FLEXI_up_EVs.bed > inputs/FLEXI_up_EVs.fa
bedtools getfasta -s -fi references/mm10.fa -bed inputs/FLEXI_up_cells.bed > inputs/FLEXI_up_cells.fa
bedtools getfasta -s -fi references/mm10.fa -bed inputs/mm10.GENCODE_VM23.UCSC.introns200bp.subset.bed > inputs/introns200bp.fa


# Scrambled fasta sequence. This step could be removed: it is now done automatically for ZScore computations
python scripts/Fasta_Scrambler.py inputs/FLEXI_up_EVs.fa inputs/FLEXI_up_EVs.scrambled.fa
python scripts/Fasta_Scrambler.py inputs/FLEXI_up_cells.fa inputs/FLEXI_up_cells.scrambled.fa
python scripts/Fasta_Scrambler.py inputs/introns200bp.fa inputs/introns200bp.scrambled.fa


# Run Global GCcontent and MFE
python scripts/RNAfoldMeasures.py --FastaFile inputs/FLEXI_up_EVs.fa --FastaFileScrambled inputs/FLEXI_up_EVs.scrambled.fa --OutFile results/FLEXI_up_EVs.folding.csv
python scripts/RNAfoldMeasures.py --FastaFile inputs/FLEXI_up_cells.fa --FastaFileScrambled inputs/FLEXI_up_cells.scrambled.fa --OutFile results/FLEXI_up_cells.folding.csv
python scripts/RNAfoldMeasures.py --FastaFile inputs/introns200bp.fa --FastaFileScrambled inputs/introns200bp.scrambled.fa --OutFile results/introns200bp.folding.csv
```

``` r
FLEXI_up_EVs <- read.csv('FLEXI_up_EVs.folding.csv', row.names=1)
FLEXI_up_cells <- read.csv('FLEXI_up_cells.folding.csv', row.names=1)
introns200b <- read.csv('introns200bp.folding.csv', row.names=1)

ggplot() +
  geom_boxplot(data = FLEXI_up_EVs, aes(x='EV', y=GCcontent)) +
  geom_boxplot(data = FLEXI_up_cells, aes(x='Cells', y=GCcontent)) +
  geom_boxplot(data = introns200b, aes(x='Introns200bp', y=GCcontent)) +
  labs(title='GC content', x='') +
  theme_bw() +
  scale_x_discrete(limits = c('EV', 'Cells', 'Introns200bp'))
```

    ## Warning: Removed 9 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

    ## Warning: Removed 620 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

![](FLEXIs_files/figure-gfm/Plot%20Global%20FLEXIs-1.png)<!-- -->

``` r
custom_labels <- c('EV', 'EV_scrbld', 'Cells', 'Cells_scrbld')
ggplot() +
  geom_boxplot(data = FLEXI_up_EVs, aes(x=1, y=MFE_flat)) +
  geom_boxplot(data = FLEXI_up_EVs, aes(x=2, y=MFE_scrambled_flat)) +
  geom_boxplot(data = FLEXI_up_cells, aes(x=3, y=MFE_flat)) +
  geom_boxplot(data = FLEXI_up_cells, aes(x=4, y=MFE_scrambled_flat)) +
  geom_boxplot(data = introns200b, aes(x=5, y=MFE_flat)) +
  geom_boxplot(data = introns200b, aes(x=6, y=MFE_scrambled_flat)) +
  labs(title='MFE', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels)
```

    ## Warning: Removed 9 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

    ## Warning: Removed 9 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

    ## Warning: Removed 620 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).
    ## Removed 620 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

![](FLEXIs_files/figure-gfm/Plot%20Global%20FLEXIs-2.png)<!-- -->

``` r
custom_labels <- c('EV', 'introns200bp')
ggplot() +
  geom_boxplot(data = FLEXI_up_EVs, aes(x=1, y=Zscore)) +
  #geom_boxplot(data = FLEXI_up_cells, aes(x=2, y=Zscore)) +
  geom_boxplot(data = introns200b, aes(x=2, y=Zscore)) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  labs(title='Zscore', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels)
```

    ## Warning: Removed 6 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

![](FLEXIs_files/figure-gfm/Plot%20Global%20FLEXIs-3.png)<!-- -->

``` r
library(rstatix)
```

    ## 
    ## Attaching package: 'rstatix'

    ## The following object is masked from 'package:stats':
    ## 
    ##     filter

``` r
FLEXI_up_EVs <- read.csv('FLEXI_up_EVs.folding.csv', row.names=1)
FLEXI_up_cells <- read.csv('FLEXI_up_cells.folding.csv', row.names=1)
introns200b <- read.csv('introns200bp.folding.csv', row.names=1)


# Add sample identifiers and concatenate
concatenated_df <- bind_rows(
    FLEXI_up_EVs %>% mutate(sample = "EVs"),
    #FLEXI_up_cells %>% mutate(sample = "Cells"),
    introns200b %>% mutate(sample = "Introns200bp")
)






pwc <- concatenated_df %>%
  wilcox_test(GCcontent ~ sample, p.adjust.method = "holm")


pwc <- pwc %>% add_xy_position(x = "sample")
ggboxplot(concatenated_df, x = "sample", y = "GCcontent", add = "point") +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    subtitle = get_pwc_label(pwc),
    caption = '',
    x = ''
  ) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  theme_bw()
```

    ## Warning: Removed 629 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

    ## Warning: Removed 629 rows containing missing values or values outside the scale range
    ## (`geom_point()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-1-1.png)<!-- -->

``` r
#ggsave(paste0(name,"_ciri_boxplot.pdf"))
```

``` r
t.test(FLEXI_up_EVs$GCcontent, FLEXI_up_cells$GCcontent)
```

    ## 
    ##  Welch Two Sample t-test
    ## 
    ## data:  FLEXI_up_EVs$GCcontent and FLEXI_up_cells$GCcontent
    ## t = 8.0393, df = 15.853, p-value = 5.546e-07
    ## alternative hypothesis: true difference in means is not equal to 0
    ## 95 percent confidence interval:
    ##  0.1733126 0.2975757
    ## sample estimates:
    ## mean of x mean of y 
    ## 0.6275184 0.3920742

``` r
t.test(FLEXI_up_EVs$GCcontent, introns200b$GCcontent)
```

    ## 
    ##  Welch Two Sample t-test
    ## 
    ## data:  FLEXI_up_EVs$GCcontent and introns200b$GCcontent
    ## t = 13.425, df = 454.43, p-value < 2.2e-16
    ## alternative hypothesis: true difference in means is not equal to 0
    ## 95 percent confidence interval:
    ##  0.08202115 0.11015313
    ## sample estimates:
    ## mean of x mean of y 
    ## 0.6275184 0.5314312

``` r
t.test(FLEXI_up_cells$GCcontent, introns200b$GCcontent)
```

    ## 
    ##  Welch Two Sample t-test
    ## 
    ## data:  FLEXI_up_cells$GCcontent and introns200b$GCcontent
    ## t = -4.7463, df = 16.016, p-value = 0.0002185
    ## alternative hypothesis: true difference in means is not equal to 0
    ## 95 percent confidence interval:
    ##  -0.20159512 -0.07711887
    ## sample estimates:
    ## mean of x mean of y 
    ## 0.3920742 0.5314312

``` r
t.test(FLEXI_up_EVs$MFE_flat, FLEXI_up_cells$MFE_flat)
```

    ## 
    ##  Welch Two Sample t-test
    ## 
    ## data:  FLEXI_up_EVs$MFE_flat and FLEXI_up_cells$MFE_flat
    ## t = -4.5546, df = 16.38, p-value = 0.000307
    ## alternative hypothesis: true difference in means is not equal to 0
    ## 95 percent confidence interval:
    ##  -21.901060  -8.006835
    ## sample estimates:
    ## mean of x mean of y 
    ## -35.52895 -20.57500

``` r
t.test(FLEXI_up_EVs$MFE_scrambled_flat, FLEXI_up_cells$MFE_scrambled_flat)
```

    ## 
    ##  Welch Two Sample t-test
    ## 
    ## data:  FLEXI_up_EVs$MFE_scrambled_flat and FLEXI_up_cells$MFE_scrambled_flat
    ## t = -3.1673, df = 16.359, p-value = 0.005845
    ## alternative hypothesis: true difference in means is not equal to 0
    ## 95 percent confidence interval:
    ##  -17.639800  -3.509541
    ## sample estimates:
    ## mean of x mean of y 
    ## -31.09342 -20.51875

``` r
t.test(FLEXI_up_EVs$MFE_flat, FLEXI_up_EVs$MFE_scrambled_flat)
```

    ## 
    ##  Welch Two Sample t-test
    ## 
    ## data:  FLEXI_up_EVs$MFE_flat and FLEXI_up_EVs$MFE_scrambled_flat
    ## t = -4.5765, df = 301.97, p-value = 6.914e-06
    ## alternative hypothesis: true difference in means is not equal to 0
    ## 95 percent confidence interval:
    ##  -6.342742 -2.528311
    ## sample estimates:
    ## mean of x mean of y 
    ## -35.52895 -31.09342

``` r
t.test(FLEXI_up_cells$MFE_flat, FLEXI_up_cells$MFE_scrambled_flat)
```

    ## 
    ##  Welch Two Sample t-test
    ## 
    ## data:  FLEXI_up_cells$MFE_flat and FLEXI_up_cells$MFE_scrambled_flat
    ## t = -0.012278, df = 29.991, p-value = 0.9903
    ## alternative hypothesis: true difference in means is not equal to 0
    ## 95 percent confidence interval:
    ##  -9.412441  9.299942
    ## sample estimates:
    ## mean of x mean of y 
    ## -20.57500 -20.51875

``` r
t.test(introns200b$MFE_flat, introns200b$MFE_scrambled_flat)
```

    ## 
    ##  Welch Two Sample t-test
    ## 
    ## data:  introns200b$MFE_flat and introns200b$MFE_scrambled_flat
    ## t = -1.568, df = 720.16, p-value = 0.1173
    ## alternative hypothesis: true difference in means is not equal to 0
    ## 95 percent confidence interval:
    ##  -4.4226711  0.4951021
    ## sample estimates:
    ## mean of x mean of y 
    ## -34.49470 -32.53091

``` r
cor(FLEXI_up_EVs$GCcontent, FLEXI_up_EVs$MFE_flat)
```

    ## [1] NA

``` r
cor(FLEXI_up_EVs$GCcontent, FLEXI_up_EVs$MFE_scrambled_flat)
```

    ## [1] NA

``` r
cor(FLEXI_up_cells$GCcontent, FLEXI_up_cells$MFE_flat)
```

    ## [1] -0.7447485

``` r
cor(FLEXI_up_cells$GCcontent, FLEXI_up_cells$MFE_scrambled_flat)
```

    ## [1] -0.7554529

``` r
WC1 <- read.csv('dedNA_WC1.5UTR.MFE.sliding.csv')
WC2 <- read.csv('dedNA_WC2.5UTR.MFE.sliding.csv')
WC3 <- read.csv('dedNA_WC3.5UTR.MFE.sliding.csv')
WC4 <- read.csv('dedNA_WC4.5UTR.MFE.sliding.csv')
WC5 <- read.csv('dedNA_WC5.5UTR.MFE.sliding.csv')
EV1 <- read.csv('dedNA_EV1.5UTR.MFE.sliding.csv')
EV2 <- read.csv('dedNA_EV2.5UTR.MFE.sliding.csv')
EV3 <- read.csv('dedNA_EV3.5UTR.MFE.sliding.csv')
EV4 <- read.csv('dedNA_EV4.5UTR.MFE.sliding.csv')
EV5 <- read.csv('dedNA_EV5.5UTR.MFE.sliding.csv')

group.colors <- c('WC' = 'darkgrey',
                  'EV' = 'lightblue')

ggplot() +
  geom_line(data = WC1, aes(x = X, y=Total_Zscore, color = 'WC')) +
  geom_line(data = WC2, aes(x = X, y=Total_Zscore, color = 'WC')) +
  geom_line(data = WC3, aes(x = X, y=Total_Zscore, color = 'WC')) +
  geom_line(data = WC4, aes(x = X, y=Total_Zscore, color = 'WC')) +
  geom_line(data = WC5, aes(x = X, y=Total_Zscore, color = 'WC')) +
  geom_line(data = EV1, aes(x = X, y=Total_Zscore, color = 'EV')) +
  geom_line(data = EV2, aes(x = X, y=Total_Zscore, color = 'EV')) +
  geom_line(data = EV3, aes(x = X, y=Total_Zscore, color = 'EV')) +
  geom_line(data = EV4, aes(x = X, y=Total_Zscore, color = 'EV')) +
  geom_line(data = EV5, aes(x = X, y=Total_Zscore, color = 'EV')) +
  labs(title='Zscore in sliding window', x="Position in 5'UTRs") +
  ylim(-3, 3) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

    ## Warning: Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

``` r
ggplot() +
  geom_line(data = WC1, aes(x = X, y=Total_MFE, color = 'WC')) +
  geom_line(data = WC2, aes(x = X, y=Total_MFE, color = 'WC')) +
  geom_line(data = WC3, aes(x = X, y=Total_MFE, color = 'WC')) +
  geom_line(data = WC4, aes(x = X, y=Total_MFE, color = 'WC')) +
  geom_line(data = WC5, aes(x = X, y=Total_MFE, color = 'WC')) +
  geom_line(data = EV1, aes(x = X, y=Total_MFE, color = 'EV')) +
  geom_line(data = EV2, aes(x = X, y=Total_MFE, color = 'EV')) +
  geom_line(data = EV3, aes(x = X, y=Total_MFE, color = 'EV')) +
  geom_line(data = EV4, aes(x = X, y=Total_MFE, color = 'EV')) +
  geom_line(data = EV5, aes(x = X, y=Total_MFE, color = 'EV')) +
  labs(title='MFE in sliding window', x="Position in 5'UTRs") +
  #ylim(0.4, 0.7) +
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

    ## Warning: Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-4-2.png)<!-- -->

``` r
ggplot() +
  geom_line(data = WC1, aes(x = X, y=Total_GCcontent, color = 'WC')) +
  geom_line(data = WC2, aes(x = X, y=Total_GCcontent, color = 'WC')) +
  geom_line(data = WC3, aes(x = X, y=Total_GCcontent, color = 'WC')) +
  geom_line(data = WC4, aes(x = X, y=Total_GCcontent, color = 'WC')) +
  geom_line(data = WC5, aes(x = X, y=Total_GCcontent, color = 'WC')) +
  geom_line(data = EV1, aes(x = X, y=Total_GCcontent, color = 'EV')) +
  geom_line(data = EV2, aes(x = X, y=Total_GCcontent, color = 'EV')) +
  geom_line(data = EV3, aes(x = X, y=Total_GCcontent, color = 'EV')) +
  geom_line(data = EV4, aes(x = X, y=Total_GCcontent, color = 'EV')) +
  geom_line(data = EV5, aes(x = X, y=Total_GCcontent, color = 'EV')) +
  labs(title='GCcontent in sliding window', x="Position in 5'UTRs") +
  ylim(0.4, 0.7) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',) +
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

    ## Warning: Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

    ## Warning: Removed 1 row containing missing values or values outside the scale range
    ## (`geom_hline()`).
    ## Removed 1 row containing missing values or values outside the scale range
    ## (`geom_hline()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-4-3.png)<!-- -->

``` r
WC1 <- read.csv('dedNA_WC1.5UTR.shuff.MFE.sliding.csv')
WC2 <- read.csv('dedNA_WC2.5UTR.shuff.MFE.sliding.csv')
WC3 <- read.csv('dedNA_WC3.5UTR.shuff.MFE.sliding.csv')
WC4 <- read.csv('dedNA_WC4.5UTR.shuff.MFE.sliding.csv')
WC5 <- read.csv('dedNA_WC5.5UTR.shuff.MFE.sliding.csv')
EV1 <- read.csv('dedNA_EV1.5UTR.shuff.MFE.sliding.csv')
EV2 <- read.csv('dedNA_EV2.5UTR.shuff.MFE.sliding.csv')
EV3 <- read.csv('dedNA_EV3.5UTR.shuff.MFE.sliding.csv')
EV4 <- read.csv('dedNA_EV4.5UTR.shuff.MFE.sliding.csv')
EV5 <- read.csv('dedNA_EV5.5UTR.shuff.MFE.sliding.csv')

group.colors <- c('WC random' = 'darkgrey',
                  'EV random' = 'lightblue')

ggplot() +
  geom_line(data = WC1, aes(x = X, y=Total_Zscore, color = 'WC random')) +
  geom_line(data = WC2, aes(x = X, y=Total_Zscore, color = 'WC random')) +
  geom_line(data = WC3, aes(x = X, y=Total_Zscore, color = 'WC random')) +
  geom_line(data = WC4, aes(x = X, y=Total_Zscore, color = 'WC random')) +
  geom_line(data = WC5, aes(x = X, y=Total_Zscore, color = 'WC random')) +
  geom_line(data = EV1, aes(x = X, y=Total_Zscore, color = 'EV random')) +
  geom_line(data = EV2, aes(x = X, y=Total_Zscore, color = 'EV random')) +
  geom_line(data = EV3, aes(x = X, y=Total_Zscore, color = 'EV random')) +
  geom_line(data = EV4, aes(x = X, y=Total_Zscore, color = 'EV random')) +
  geom_line(data = EV5, aes(x = X, y=Total_Zscore, color = 'EV random')) +
  labs(title='Zscore in sliding window', x="Position in 5'UTRs") +
  ylim(-3, 3) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

    ## Warning: Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

``` r
ggplot() +
  geom_line(data = WC1, aes(x = X, y=Total_GCcontent, color = 'WC random')) +
  geom_line(data = WC2, aes(x = X, y=Total_GCcontent, color = 'WC random')) +
  geom_line(data = WC3, aes(x = X, y=Total_GCcontent, color = 'WC random')) +
  geom_line(data = WC4, aes(x = X, y=Total_GCcontent, color = 'WC random')) +
  geom_line(data = WC5, aes(x = X, y=Total_GCcontent, color = 'WC random')) +
  geom_line(data = EV1, aes(x = X, y=Total_GCcontent, color = 'EV random')) +
  geom_line(data = EV2, aes(x = X, y=Total_GCcontent, color = 'EV random')) +
  geom_line(data = EV3, aes(x = X, y=Total_GCcontent, color = 'EV random')) +
  geom_line(data = EV4, aes(x = X, y=Total_GCcontent, color = 'EV random')) +
  geom_line(data = EV5, aes(x = X, y=Total_GCcontent, color = 'EV random')) +
  labs(title='GCcontent in sliding window', x="Position in 5'UTRs") +
  ylim(0.4, 0.7) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',) +
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

    ## Warning: Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

    ## Warning: Removed 1 row containing missing values or values outside the scale range
    ## (`geom_hline()`).
    ## Removed 1 row containing missing values or values outside the scale range
    ## (`geom_hline()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-5-2.png)<!-- -->

``` r
WC1 <- read.csv('dedNA_WC1.5UTR.lengths', sep = '\t', header = FALSE)
WC2 <- read.csv('dedNA_WC2.5UTR.lengths', sep = '\t', header = FALSE)
WC3 <- read.csv('dedNA_WC3.5UTR.lengths', sep = '\t', header = FALSE)
WC4 <- read.csv('dedNA_WC4.5UTR.lengths', sep = '\t', header = FALSE)
WC5 <- read.csv('dedNA_WC5.5UTR.lengths', sep = '\t', header = FALSE)
EV1 <- read.csv('dedNA_EV1.5UTR.lengths', sep = '\t', header = FALSE)
EV2 <- read.csv('dedNA_EV2.5UTR.lengths', sep = '\t', header = FALSE)
EV3 <- read.csv('dedNA_EV3.5UTR.lengths', sep = '\t', header = FALSE)
EV4 <- read.csv('dedNA_EV4.5UTR.lengths', sep = '\t', header = FALSE)
EV5 <- read.csv('dedNA_EV5.5UTR.lengths', sep = '\t', header = FALSE)

group.colors <- c('WC' = 'darkgrey',
                  'EV' = 'lightblue')

ggplot() +
  geom_density(data = WC1, aes(x = V1, color = 'WC'), size = 1) +
  geom_density(data = WC2, aes(x = V1, color = 'WC'), size = 1) +
  geom_density(data = WC3, aes(x = V1, color = 'WC'), size = 1) +
  geom_density(data = WC4, aes(x = V1, color = 'WC'), size = 1) +
  geom_density(data = WC5, aes(x = V1, color = 'WC'), size = 1) +
  geom_density(data = EV1, aes(x = V1, color = 'EV'), size = 1) +
  geom_density(data = EV2, aes(x = V1, color = 'EV'), size = 1) +
  geom_density(data = EV3, aes(x = V1, color = 'EV'), size = 1) +
  geom_density(data = EV4, aes(x = V1, color = 'EV'), size = 1) +
  geom_density(data = EV5, aes(x = V1, color = 'EV'), size = 1) +
  xlim(0, 500) + 
  theme_classic(base_size = 20) +
  labs(y = 'Density',
       x = 'Length (bp)',
       title = "Peaks in 5'UTRs") +
  scale_color_manual(values=group.colors, name='') 
```

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Warning: Removed 31 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 9 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 5 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 20 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 32 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 9 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 10 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 8 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 11 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 7 rows containing non-finite outside the scale range
    ## (`stat_density()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-6-1.png)<!-- -->

``` bash
bash scripts/FLEXIs.sh
```

``` r
DiffExp <- read.table('consensus_peaks.5UTR.DiffExp.tsv')

# Calculate -log10(p-value)
DiffExp$logP <- -log10(DiffExp$padj)

# Define thresholds for significance (adjust as needed)
logFC_cutoff <- 1
pval_cutoff <- 0.05

# Label significant points
DiffExp$Significance <- "Not Significant"
DiffExp$Significance[DiffExp$log2FoldChange > logFC_cutoff & DiffExp$padj < pval_cutoff] <- "Upregulated"
DiffExp$Significance[DiffExp$log2FoldChange < -logFC_cutoff & DiffExp$padj < pval_cutoff] <- "Downregulated"


# Plot volcano
ggplot(DiffExp, aes(x = log2FoldChange, y = logP)) +
    geom_point(aes(color = Significance), alpha = 0.6) +
    scale_color_manual(values = c("red", "gray", "blue")) +   # Color for each significance category
    labs(title = "5' UTRs Peaks",
         x = "Log2 Fold Change",
         y = "-Log10 P-value") +
    geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff), linetype = "dashed") +  # Threshold lines for logFC
    geom_hline(yintercept = -log10(pval_cutoff), linetype = "dashed") +             # Threshold line for p-value
    theme_minimal()
```

    ## Warning: Removed 2 rows containing missing values or values outside the scale range
    ## (`geom_point()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

``` r
upregulated <- read.csv('merged_peaks.5UTR.DiffExp.upregulated.200bp.MFE.sliding.csv')
downregulated <- read.csv('merged_peaks.5UTR.DiffExp.downregulated.200bp.MFE.sliding.csv')

group.colors <- c('Downregulated' = 'red',
                  'Upregulated' = 'blue')

ggplot() +
  geom_line(data = upregulated, aes(x = X, y=Total_Zscore, color = 'Upregulated')) +
  geom_line(data = downregulated, aes(x = X, y=Total_Zscore, color = 'Downregulated')) +
  labs(title='Zscore in sliding window', x="Position in peak") +
  ylim(-3, 3) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

    ## Warning: Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

``` r
ggplot() +
  geom_line(data = upregulated, aes(x = X, y=Total_GCcontent, color = 'Upregulated')) +
  geom_line(data = downregulated, aes(x = X, y=Total_GCcontent, color = 'Downregulated')) +
  labs(title='GCcontent in sliding window', x="Position in peak") +
  ylim(0.4, 0.7) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',) +
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

    ## Warning: Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 11 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

    ## Warning: Removed 1 row containing missing values or values outside the scale range
    ## (`geom_hline()`).
    ## Removed 1 row containing missing values or values outside the scale range
    ## (`geom_hline()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-9-2.png)<!-- -->

``` r
upregulated <- read.csv('merged_peaks.5UTR.DiffExp.upregulated.bed', sep = '\t', header = FALSE)
downregulated <- read.csv('merged_peaks.5UTR.DiffExp.downregulated.bed', sep = '\t', header = FALSE)


group.colors <- c('Downregulated' = 'red',
                  'Upregulated' = 'blue')

ggplot() +
  geom_density(data = upregulated, aes(x = V3-V2, color = 'Upregulated'), size = 1) +
  geom_density(data = downregulated, aes(x = V3-V2, color = 'Downregulated'), size = 1) +

  xlim(0, 500) + 
  theme_classic(base_size = 20) +
  labs(y = 'Density',
       x = 'Length (bp)',
       title = "Peaks in 5'UTRs") +
  scale_color_manual(values=group.colors, name='') 
```

    ## Warning: Removed 17 rows containing non-finite outside the scale range
    ## (`stat_density()`).

    ## Warning: Removed 2 rows containing non-finite outside the scale range
    ## (`stat_density()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

``` r
Upregulated <- read.csv('merged_peaks.5UTR.DiffExp.upregulated.folding.csv', row.names=1)
Downregulated <- read.csv('merged_peaks.5UTR.DiffExp.downregulated.folding.csv', row.names=1)
Random <- read.csv('merged_peaks.5UTR.DiffExp.shuff.folding.csv', row.names=1)

custom_labels <- c('Upregulated', 'Downregulated', 'Random')


ggplot() +
  geom_boxplot(data = Upregulated, aes(x='Upregulated', y=GCcontent)) +
  geom_boxplot(data = Downregulated, aes(x='Downregulated', y=GCcontent)) +
  geom_boxplot(data = Random, aes(x='Random', y=GCcontent)) +
  labs(title='GC content', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels)
```

    ## Warning: Removed 26 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

``` r
ggplot() +
  geom_boxplot(data = Upregulated, aes(x='Upregulated', y=MFE_flat)) +
  geom_boxplot(data = Downregulated, aes(x='Downregulated', y=MFE_flat)) +
  geom_boxplot(data = Random, aes(x='Random', y=MFE_flat)) +
  labs(title='MFE', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels) +
  ylim(-100, 0) 
```

    ## Warning: Removed 64 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

    ## Warning: Removed 14 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

    ## Warning: Removed 95 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

![](FLEXIs_files/figure-gfm/unnamed-chunk-11-2.png)<!-- -->

``` r
ggplot() +
  geom_boxplot(data = Upregulated, aes(x=1, y=Zscore)) +
  geom_boxplot(data = Downregulated, aes(x=2, y=Zscore)) +
  geom_boxplot(data = Random, aes(x=3, y=Zscore)) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  labs(title='Zscore', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels)
```

![](FLEXIs_files/figure-gfm/unnamed-chunk-11-3.png)<!-- -->
