RNAs in Extracellular Vesicles
================
Wilfried Guiblet
2024-12-06

# I. FLEXIs

## I.1 Global GCcontent and Minimum Free Energy

``` bash

# Create negative control - random introns shorter than 200 bp
awk '{if ($3-$2 <=200) print $0}' references/mm10.GENCODE_VM23.UCSC.introns.bed > references/mm10.GENCODE_VM23.UCSC.introns200bp.bed
shuf -n 200 references/mm10.GENCODE_VM23.UCSC.introns200bp.bed > inputs/mm10.GENCODE_VM23.UCSC.introns200bp.subset.bed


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
FLEXI_up_EVs <- read.csv('output_files/FLEXI_up_EVs.folding.csv', row.names=1)
FLEXI_up_cells <- read.csv('output_files/FLEXI_up_cells.folding.csv', row.names=1)
introns200b <- read.csv('output_files/introns200bp.folding.csv', row.names=1)

head(FLEXI_up_EVs)
```

    ##                               Gcontent GCcontent   MFE MFE_G4 MFE_scrambled
    ## chr1:75185846-75185950(-)    0.3557692 0.6057692 -40.8  -40.8         -38.8
    ## chr1:88277286-88277373(-)    0.4252874 0.7701149 -40.4  -40.4         -44.0
    ## chr10:128276624-128276747(+) 0.3414634 0.5934959 -46.9  -46.9         -50.4
    ## chr10:128911870-128911967(+) 0.3402062 0.5876289 -40.4  -46.9         -28.8
    ## chr10:39533711-39533808(+)   0.3092784 0.5773196 -33.3  -33.3         -28.8
    ## chr10:78405480-78405565(-)   0.3176471 0.5764706 -26.1  -26.1         -35.1
    ##                              MFE_G4_scrambled     Zscore  Zscore_G4
    ## chr1:75185846-75185950(-)               -38.8 -1.2795071 -1.3361742
    ## chr1:88277286-88277373(-)               -44.0  0.9140650  0.7433490
    ## chr10:128276624-128276747(+)            -50.4 -1.0418883 -0.7408230
    ## chr10:128911870-128911967(+)            -28.8 -2.4940312 -4.6810875
    ## chr10:39533711-39533808(+)              -28.8 -1.3226812 -0.9315546
    ## chr10:78405480-78405565(-)              -35.1  0.1481971  0.1972206

``` r
ggplot() +
  geom_boxplot(data = FLEXI_up_EVs, aes(x='EV', y=Gcontent)) +
  geom_boxplot(data = FLEXI_up_cells, aes(x='Cells', y=Gcontent)) +
  geom_boxplot(data = introns200b, aes(x='Introns200bp', y=Gcontent)) +
  labs(title='G content', x='') +
  theme_bw() +
  scale_x_discrete(limits = c('EV', 'Cells', 'Introns200bp'))
```

![](FLEXIs_files/figure-gfm/Plot%20Global%20Gcontent%20FLEXIs-1.png)<!-- -->

``` r
ggplot() +
  geom_boxplot(data = FLEXI_up_EVs, aes(x='EV', y=GCcontent)) +
  geom_boxplot(data = FLEXI_up_cells, aes(x='Cells', y=GCcontent)) +
  geom_boxplot(data = introns200b, aes(x='Introns200bp', y=GCcontent)) +
  labs(title='GC content', x='') +
  theme_bw() +
  scale_x_discrete(limits = c('EV', 'Cells', 'Introns200bp'))
```

![](FLEXIs_files/figure-gfm/Plot%20Global%20GCcontent%20FLEXIs-1.png)<!-- -->

``` r
custom_labels <- c('EV', 'EV_G4', 'Cells', 'Cells_G4', 'Introns200bp', 'Introns200bp_G4')
ggplot() +
  geom_boxplot(data = FLEXI_up_EVs, aes(x=1, y=MFE)) +
  geom_boxplot(data = FLEXI_up_EVs, aes(x=2, y=MFE_G4)) +
  geom_boxplot(data = FLEXI_up_cells, aes(x=3, y=MFE)) +
  geom_boxplot(data = FLEXI_up_cells, aes(x=4, y=MFE_G4)) +
  geom_boxplot(data = introns200b, aes(x=5, y=MFE_G4)) +
  geom_boxplot(data = introns200b, aes(x=6, y=MFE_G4)) +
  labs(title='MFE', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels)
```

![](FLEXIs_files/figure-gfm/Plot%20Global%20MFE%20FLEXIs-1.png)<!-- -->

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

![](FLEXIs_files/figure-gfm/Plot%20Global%20Zscore%20FLEXIs-1.png)<!-- -->

``` r
custom_labels <- c('EV', 'introns200bp')
ggplot() +
  geom_boxplot(data = FLEXI_up_EVs, aes(x=1, y=Zscore_G4)) +
  #geom_boxplot(data = FLEXI_up_cells, aes(x=2, y=Zscore)) +
  geom_boxplot(data = introns200b, aes(x=2, y=Zscore_G4)) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  labs(title='Zscore G4', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels)
```

![](FLEXIs_files/figure-gfm/Plot%20Global%20Zscore%20G4%20FLEXIs-1.png)<!-- -->

``` r
FLEXI_up_EVs <- read.csv('output_files/FLEXI_up_EVs.folding.csv', row.names=1)
FLEXI_up_cells <- read.csv('output_files/FLEXI_up_cells.folding.csv', row.names=1)
introns200b <- read.csv('output_files/introns200bp.folding.csv', row.names=1)

# Add sample identifiers and concatenate
concatenated_df <- bind_rows(
    FLEXI_up_EVs %>% mutate(sample = "EVs"),
    #FLEXI_up_cells %>% mutate(sample = "Cells"),
    introns200b %>% mutate(sample = "Introns200bp")
)

pwc <- concatenated_df %>%
  wilcox_test(GCcontent ~ sample, p.adjust.method = "holm")

pwc <- pwc %>% add_xy_position(x = "sample")
ggboxplot(concatenated_df, x = "sample", y = "GCcontent") +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    subtitle = get_pwc_label(pwc),
    caption = '',
    x = ''
  ) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  theme_bw()
```

![](FLEXIs_files/figure-gfm/Plot%20Global%20GCcontent%20+%20Wilcoxon%20FLEXIs-1.png)<!-- -->

# II. 5’ UTRs peaks

## II.1 Sliding GCcontent and Minimum Free Energy

``` r
WC1 <- read.csv('output_files/dedNA_WC1.5UTR.MFE.sliding.csv')
WC2 <- read.csv('output_files/dedNA_WC2.5UTR.MFE.sliding.csv')
WC3 <- read.csv('output_files/dedNA_WC3.5UTR.MFE.sliding.csv')
WC4 <- read.csv('output_files/dedNA_WC4.5UTR.MFE.sliding.csv')
WC5 <- read.csv('output_files/dedNA_WC5.5UTR.MFE.sliding.csv')
EV1 <- read.csv('output_files/dedNA_EV1.5UTR.MFE.sliding.csv')
EV2 <- read.csv('output_files/dedNA_EV2.5UTR.MFE.sliding.csv')
EV3 <- read.csv('output_files/dedNA_EV3.5UTR.MFE.sliding.csv')
EV4 <- read.csv('output_files/dedNA_EV4.5UTR.MFE.sliding.csv')
EV5 <- read.csv('output_files/dedNA_EV5.5UTR.MFE.sliding.csv')

group.colors <- c('WC' = 'darkgrey',
                  'EV' = 'lightblue')

head(WC1)
```

    ##    X Total_Gcontent Total_GCcontent Total_MFE Total_MFE_G4 Total_ZScore
    ## 1 11      0.2796093       0.5763126 -2.915385    -3.376923   -0.5359513
    ## 2 12      0.2918193       0.5787546 -2.843590    -3.305128   -0.3051887
    ## 3 13      0.2905983       0.5677656 -2.838462    -3.300000   -0.3320986
    ## 4 14      0.2967033       0.5787546 -2.594872    -3.181538   -0.1259342
    ## 5 15      0.2918193       0.5750916 -2.676923    -3.217436   -0.2404217
    ## 6 16      0.2954823       0.5787546 -2.676923    -3.266154   -0.1967994
    ##   Total_ZScore_G4
    ## 1      -0.5803717
    ## 2      -0.4143591
    ## 3      -0.4284764
    ## 4      -0.2286950
    ## 5      -0.4062284
    ## 6      -0.3258209

``` r
ggplot() +
  geom_line(data = WC1, aes(x = X, y=Total_ZScore, color = 'WC')) +
  geom_line(data = WC2, aes(x = X, y=Total_ZScore, color = 'WC')) +
  geom_line(data = WC3, aes(x = X, y=Total_ZScore, color = 'WC')) +
  geom_line(data = WC4, aes(x = X, y=Total_ZScore, color = 'WC')) +
  geom_line(data = WC5, aes(x = X, y=Total_ZScore, color = 'WC')) +
  geom_line(data = EV1, aes(x = X, y=Total_ZScore, color = 'EV')) +
  geom_line(data = EV2, aes(x = X, y=Total_ZScore, color = 'EV')) +
  geom_line(data = EV3, aes(x = X, y=Total_ZScore, color = 'EV')) +
  geom_line(data = EV4, aes(x = X, y=Total_ZScore, color = 'EV')) +
  geom_line(data = EV5, aes(x = X, y=Total_ZScore, color = 'EV')) +
  labs(title='Zscore in sliding window', x="Position in 5'UTRs") +
  ylim(-3, 3) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

![](FLEXIs_files/figure-gfm/Plot%20Sliding%20Zscore-1.png)<!-- -->

``` r
ggplot() +
  geom_line(data = WC1, aes(x = X, y=Total_ZScore_G4, color = 'WC')) +
  geom_line(data = WC2, aes(x = X, y=Total_ZScore_G4, color = 'WC')) +
  geom_line(data = WC3, aes(x = X, y=Total_ZScore_G4, color = 'WC')) +
  geom_line(data = WC4, aes(x = X, y=Total_ZScore_G4, color = 'WC')) +
  geom_line(data = WC5, aes(x = X, y=Total_ZScore_G4, color = 'WC')) +
  geom_line(data = EV1, aes(x = X, y=Total_ZScore_G4, color = 'EV')) +
  geom_line(data = EV2, aes(x = X, y=Total_ZScore_G4, color = 'EV')) +
  geom_line(data = EV3, aes(x = X, y=Total_ZScore_G4, color = 'EV')) +
  geom_line(data = EV4, aes(x = X, y=Total_ZScore_G4, color = 'EV')) +
  geom_line(data = EV5, aes(x = X, y=Total_ZScore_G4, color = 'EV')) +
  labs(title='Zscore G4  in sliding window', x="Position in 5'UTRs") +
  ylim(-3, 3) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

![](FLEXIs_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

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

![](FLEXIs_files/figure-gfm/Plot%20Sliding%20MFE-1.png)<!-- -->

``` r
ggplot() +
  geom_line(data = WC1, aes(x = X, y=Total_MFE_G4, color = 'WC')) +
  geom_line(data = WC2, aes(x = X, y=Total_MFE_G4, color = 'WC')) +
  geom_line(data = WC3, aes(x = X, y=Total_MFE_G4, color = 'WC')) +
  geom_line(data = WC4, aes(x = X, y=Total_MFE_G4, color = 'WC')) +
  geom_line(data = WC5, aes(x = X, y=Total_MFE_G4, color = 'WC')) +
  geom_line(data = EV1, aes(x = X, y=Total_MFE_G4, color = 'EV')) +
  geom_line(data = EV2, aes(x = X, y=Total_MFE_G4, color = 'EV')) +
  geom_line(data = EV3, aes(x = X, y=Total_MFE_G4, color = 'EV')) +
  geom_line(data = EV4, aes(x = X, y=Total_MFE_G4, color = 'EV')) +
  geom_line(data = EV5, aes(x = X, y=Total_MFE_G4, color = 'EV')) +
  labs(title='MFE G4 in sliding window', x="Position in 5'UTRs") +
  #ylim(0.4, 0.7) +
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

![](FLEXIs_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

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

![](FLEXIs_files/figure-gfm/Plot%20Sliding%20GCcontent-1.png)<!-- -->

``` r
ggplot() +
  geom_line(data = WC1, aes(x = X, y=Total_Gcontent, color = 'WC')) +
  geom_line(data = WC2, aes(x = X, y=Total_Gcontent, color = 'WC')) +
  geom_line(data = WC3, aes(x = X, y=Total_Gcontent, color = 'WC')) +
  geom_line(data = WC4, aes(x = X, y=Total_Gcontent, color = 'WC')) +
  geom_line(data = WC5, aes(x = X, y=Total_Gcontent, color = 'WC')) +
  geom_line(data = EV1, aes(x = X, y=Total_Gcontent, color = 'EV')) +
  geom_line(data = EV2, aes(x = X, y=Total_Gcontent, color = 'EV')) +
  geom_line(data = EV3, aes(x = X, y=Total_Gcontent, color = 'EV')) +
  geom_line(data = EV4, aes(x = X, y=Total_Gcontent, color = 'EV')) +
  geom_line(data = EV5, aes(x = X, y=Total_Gcontent, color = 'EV')) +
  labs(title='Gcontent in sliding window', x="Position in 5'UTRs") +
  ylim(0.1, 0.5) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',) +
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

![](FLEXIs_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

## II.2 Peaks Length

``` r
WC1 <- read.csv('output_files/dedNA_WC1.5UTR.lengths', sep = '\t', header = FALSE)
WC2 <- read.csv('output_files/dedNA_WC2.5UTR.lengths', sep = '\t', header = FALSE)
WC3 <- read.csv('output_files/dedNA_WC3.5UTR.lengths', sep = '\t', header = FALSE)
WC4 <- read.csv('output_files/dedNA_WC4.5UTR.lengths', sep = '\t', header = FALSE)
WC5 <- read.csv('output_files/dedNA_WC5.5UTR.lengths', sep = '\t', header = FALSE)
EV1 <- read.csv('output_files/dedNA_EV1.5UTR.lengths', sep = '\t', header = FALSE)
EV2 <- read.csv('output_files/dedNA_EV2.5UTR.lengths', sep = '\t', header = FALSE)
EV3 <- read.csv('output_files/dedNA_EV3.5UTR.lengths', sep = '\t', header = FALSE)
EV4 <- read.csv('output_files/dedNA_EV4.5UTR.lengths', sep = '\t', header = FALSE)
EV5 <- read.csv('output_files/dedNA_EV5.5UTR.lengths', sep = '\t', header = FALSE)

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

![](FLEXIs_files/figure-gfm/Plot%20Peaks%20Length-1.png)<!-- -->

# III. 5’UTR peaks Up- and Downregulated in EVs

## III.1 Differential Expression Analysis

``` r
DiffExp <- read.table('output_files/merged_peaks.5UTR.DiffExp.tsv')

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

![](FLEXIs_files/figure-gfm/Plot%20Up-%20and%20Downregulated%20in%20EVs-1.png)<!-- -->

## III.2 Sliding GCcontent and Minimum Free Energy

``` r
upregulated <- read.csv('output_files/merged_peaks.5UTR.DiffExp.upregulated.200bp.MFE.sliding.csv')
downregulated <- read.csv('output_files/merged_peaks.5UTR.DiffExp.downregulated.200bp.MFE.sliding.csv')

group.colors <- c('Downregulated' = 'red',
                  'Upregulated' = 'blue')

head(upregulated)
```

    ##    X Total_Gcontent Total_GCcontent Total_MFE Total_MFE_G4 Total_ZScore
    ## 1 26      0.3532475       0.6642157 -15.54375    -16.83578   -0.1625750
    ## 2 27      0.3538603       0.6629902 -15.61406    -16.92172   -0.2439998
    ## 3 28      0.3520221       0.6599265 -15.58125    -16.89203   -0.2504878
    ## 4 29      0.3529412       0.6626838 -15.61875    -16.85437   -0.1572870
    ## 5 30      0.3517157       0.6596201 -15.54687    -16.79031   -0.1777208
    ## 6 31      0.3498775       0.6562500 -15.51719    -16.75281   -0.2157933
    ##   Total_ZScore_G4
    ## 1      -0.2062841
    ## 2      -0.2432103
    ## 3      -0.2218554
    ## 4      -0.2000885
    ## 5      -0.2508317
    ## 6      -0.2246519

``` r
ggplot() +
  geom_line(data = upregulated, aes(x = X, y=Total_ZScore, color = 'Upregulated')) +
  geom_line(data = downregulated, aes(x = X, y=Total_ZScore, color = 'Downregulated')) +
  labs(title='ZScore in sliding window', x="Position in peak") +
  ylim(-3, 3) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='')
```

![](FLEXIs_files/figure-gfm/Plot%20Sliding%20Zscore%20Up%20Down-1.png)<!-- -->

``` r
ggplot() +
  geom_line(data = upregulated, aes(x = X, y=Total_ZScore_G4, color = 'Upregulated')) +
  geom_line(data = downregulated, aes(x = X, y=Total_ZScore_G4, color = 'Downregulated')) +
  labs(title='ZScore G4 in sliding window', x="Position in peak") +
  ylim(-3, 3) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

![](FLEXIs_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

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

![](FLEXIs_files/figure-gfm/Plot%20Sliding%20GCcontent%20Up%20Down-1.png)<!-- -->

``` r
ggplot() +
  geom_line(data = upregulated, aes(x = X, y=Total_Gcontent, color = 'Upregulated')) +
  geom_line(data = downregulated, aes(x = X, y=Total_Gcontent, color = 'Downregulated')) +
  labs(title='Gcontent in sliding window', x="Position in peak") +
  ylim(0.1, 0.6) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',) +
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  theme_bw() +
  scale_color_manual(values=group.colors, name='') 
```

![](FLEXIs_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

## III.3 Peaks Length

``` r
upregulated <- read.csv('output_files/merged_peaks.5UTR.DiffExp.upregulated.bed', sep = '\t', header = FALSE)
downregulated <- read.csv('output_files/merged_peaks.5UTR.DiffExp.downregulated.bed', sep = '\t', header = FALSE)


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

![](FLEXIs_files/figure-gfm/Plot%20Peaks%20Length%20Up%20Down-1.png)<!-- -->

## III.4 Global GCcontent and Minimum Free Energy

``` r
Upregulated <- read.csv('output_files/merged_peaks.5UTR.DiffExp.upregulated.folding.csv', row.names=1)
Downregulated <- read.csv('output_files/merged_peaks.5UTR.DiffExp.downregulated.folding.csv', row.names=1)
Random <- read.csv('output_files/merged_peaks.5UTR.DiffExp.shuff.folding.csv', row.names=1)

custom_labels <- c('Upregulated', 'Downregulated', 'Random')
head(Upregulated)
```

    ##                           Gcontent GCcontent   MFE MFE_G4 MFE_scrambled
    ## chr9:21120392-21120525   0.2932331 0.6240602 -47.4  -47.4         -41.6
    ## chr5:137518558-137518752 0.2886598 0.5876289 -64.0  -64.0         -59.0
    ## chr3:96238850-96239004   0.3896104 0.7077922 -64.0  -64.0         -66.0
    ## chr3:96246812-96246977   0.3090909 0.6909091 -63.3  -63.3         -62.1
    ## chr8:36159701-36159866   0.1757576 0.4000000 -32.3  -32.3         -22.4
    ## chr9:57141893-57142022   0.3100775 0.6046512 -51.7  -51.7         -47.4
    ##                          MFE_G4_scrambled     Zscore  Zscore_G4
    ## chr9:21120392-21120525              -41.6 -0.7821905 -0.8009814
    ## chr5:137518558-137518752            -59.0  0.6145230  0.5059531
    ## chr3:96238850-96239004              -66.0  2.0185658  1.5629949
    ## chr3:96246812-96246977              -62.1  0.5322984  0.6226314
    ## chr8:36159701-36159866              -22.4 -0.8973702 -0.9346868
    ## chr9:57141893-57142022              -47.4 -1.6505750 -1.9448927

``` r
ggplot() +
  geom_boxplot(data = Upregulated, aes(x='Upregulated', y=GCcontent)) +
  geom_boxplot(data = Downregulated, aes(x='Downregulated', y=GCcontent)) +
  geom_boxplot(data = Random, aes(x='Random', y=GCcontent)) +
  labs(title='GC content', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels)
```

![](FLEXIs_files/figure-gfm/Plot%20Global%20GCcontent-1.png)<!-- -->

``` r
ggplot() +
  geom_boxplot(data = Upregulated, aes(x='Upregulated', y=Gcontent)) +
  geom_boxplot(data = Downregulated, aes(x='Downregulated', y=Gcontent)) +
  geom_boxplot(data = Random, aes(x='Random', y=Gcontent)) +
  labs(title='G content', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels)
```

![](FLEXIs_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

``` r
ggplot() +
  geom_boxplot(data = Upregulated, aes(x='Upregulated', y=MFE)) +
  geom_boxplot(data = Downregulated, aes(x='Downregulated', y=MFE)) +
  geom_boxplot(data = Random, aes(x='Random', y=MFE)) +
  labs(title='MFE', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels) +
  ylim(-100, 0) 
```

![](FLEXIs_files/figure-gfm/Plot%20Global%20MFE-1.png)<!-- -->

``` r
ggplot() +
  geom_boxplot(data = Upregulated, aes(x='Upregulated', y=MFE_G4)) +
  geom_boxplot(data = Downregulated, aes(x='Downregulated', y=MFE_G4)) +
  geom_boxplot(data = Random, aes(x='Random', y=MFE_G4)) +
  labs(title='MFE G4', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels) +
  ylim(-100, 0)
```

![](FLEXIs_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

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

![](FLEXIs_files/figure-gfm/Plot%20Global%20Zscore-1.png)<!-- -->

``` r
ggplot() +
  geom_boxplot(data = Upregulated, aes(x=1, y=Zscore_G4)) +
  geom_boxplot(data = Downregulated, aes(x=2, y=Zscore_G4)) +
  geom_boxplot(data = Random, aes(x=3, y=Zscore_G4)) +
  geom_hline(aes(yintercept=1.96), col='black', linetype = 'dashed',)+
  geom_hline(aes(yintercept=-1.96), col='black', linetype = 'dashed',)+
  labs(title='Zscore G4', x='') +
  theme_bw() +
  scale_x_discrete(limits = custom_labels)
```

![](FLEXIs_files/figure-gfm/unnamed-chunk-12-1.png)<!-- -->
