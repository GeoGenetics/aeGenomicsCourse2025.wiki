## Read and Alignment Filtering 

Let's go to the day1 folder, and double check that all files needed have been generated and no errors or like has happened.
```

cd /projects/course_3/scratch/groupX/day1/
```

We can now explore the alignment files with samtools. Remember that you can use the view function to inspect the contents of a BAM/SAM file. Try using the -h and -H options — notice how -H (header only) prints just the header, including log information from samtools at the bottom.

It’s also a good idea to explore the BAM file format itself and see if you can recognize any of the information in there. The BAM format is the binary version of the SAM format; you can read more in the official SAM/BAM specification
.

You can also try out the -c option, which counts the number of alignments in your BAM file.
```
module load samtools

samtools view PRI-TJPGK-CATN-26-28.bam | head -40
samtools view PRI-TJPGK-CATN-26-28.bam | head -40 | awk '{print $10}'
samtools view PRI-TJPGK-CATN-26-28.bam | head -40 | awk '{print $18}'
samtools view PRI-TJPGK-CATN-26-28.bam | head -40 | awk '{split($18, a, ":"); print a[3]}'
samtools view PRI-TJPGK-CATN-26-28.bam | head -40 | awk '{split($18, a, ":"); if (length($10) > 0) print ((length($10)-a[3]) / length($10)) * 100 }'

```
**What does the above commands do?**

### Introduction to bam-filter and Unicorn

BAM files are rich in information: not only do they store alignments, but they also contain detailed statistics that can be exploited for downstream analysis. To make working with BAM files easier, tools have been developed to filter, summarize, and extract relevant data.

One of the early tools in this space is [bam-filter](https://github.com/genomewalker/bam-filter). As its name suggests, bam-filter is designed to filter BAM files based on various statistics and criteria. It allows you to remove sequences that fail to meet specific thresholds — for example, reads below a certain length, or alignments with low mapping quality. In addition to filtering, bam-filter provides a stats function, which summarizes the dataset after filtering so you can evaluate the effect of your choices. Some options, such as reassign and lca (lowest common ancestor), are still experimental, especially when applied to eukaryotic data, but the core filtering and statistics modules are stable and widely applicable.

More recently, [Unicorn](https://github.com/GeoGenetics/unicorn) was introduced as a “twin brother” to bam-filter. It builds on the same foundations but provides a more comprehensive and streamlined framework. Unicorn not only retains the filtering capabilities of bam-filter but also integrates additional features for summarizing, analyzing, and visualizing BAM data, especially in the context of metagenomics and ancient DNA. By doing so, it aims to reduce the fragmentation of workflows and offer a single, flexible tool that can handle many of the common processing steps researchers need.

Before we explore Unicorn in practice, it’s a good idea to familiarize yourself with both repositories. Start by browsing through the README and documentation pages for [bam-filter](https://github.com/genomewalker/bam-filter) and [Unicorn](https://github.com/GeoGenetics/unicorn). Pay particular attention to the filter stats functionality, as this will be important for interpreting your results.

Please discuss in your group; (i) what options were flagged in the command above? Try and identify options that could be useful to set for obtaining a bam file with reads to references that have higher likelihood of being true? 

Let's make a new directory for the day2 (remember to change the path to your group's folder in the below command)

```
cd /projects/course_3/scratch/groupX/
```

```
mkdir day2/ 
```
and place ourselves in it

```       
cd day2/ 
```

Then we make symbolic links to the bam files in the day1 folder

```
ln -s /projects/course_3/scratch/groupX/day1/*bam .  
```
Load the modules 
```
module load filterbam samtools   
```
and execute a text command to see if we done good?
```      
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=5 --mem=80G --time=00:30:00 filterBAM filter --bam PRI-TJPGK-CATN-26-28.bam -N -A 92 -a 95 -n 50 -b 0.5 -B 0.01 -e 0.6 -t 5 --sort-by-name --sort-memory 8G --include-low-detection --stats PRI-TJPGK-CATN-26-28.stats.1.tsv.gz --stats-filtered PRI-TJPGK-CATN-26-28.stats-filtered.tsv.gz --bam-filtered PRI-TJPGK-CATN-26-28.filtered.bam

```


Here is a breakdown of the options set for 'filterBAM':
`-A 92`
Alignment identity threshold (upper bound) – maximum allowed mismatch %. Reads aligning “too well” (≥92%?) or belonging to artifacts can be flagged.

`-a 95`
Alignment identity threshold (lower bound) – minimum % identity a read must have to pass. This defines the acceptable range of alignment accuracy.

`-n 50`
Minimum number of reads per transcript (or feature). Features with fewer than 100 supporting reads may be excluded.

`-b 0.75`
Breadth of coverage – requires that at least 75% of the transcript length is covered by reads.

`-B 0.01`
Background cutoff – removes features supported at ≤1% relative abundance (helps eliminate noise/contamination).

`-e 0.6`
Evenness of coverage – requires coverage not to be too uneven (≥0.6 means more uniform coverage).

`--include-low-detection`
Don’t discard “low detection” features outright; still include them in stats (good for QC).

`--sort-by-name`
A key requirement for ngsLCA/metaDMG is that the bamfiles are sorted by readID. This can either be done by filterBAM, or it can be done using `samtools sort -n`.

`FilterBAM` outputs three files in this case, `PRI-TJPGK-CATN-26-28.stats.tsv.gz`, `PRI-TJPGK-CATN-26-28.stats-filtered.tsv.gz` and `PRI-TJPGK-CATN-26-28.filtered.bam`. The first one contain statistics for all reads and all alignments from the unfiltered bam, the filtered files contain only data from the reads their alignments which confined to the criterias set. Personally, I would always take a deep look in the *.stats.tsv.gz file, plot the key filtering values, and explore the consequences of the filters set on each different dataset. 

FilterBAM is fairly memory hungry how did your memory setting fit the actual usages?

```
sacct -u <KUID> -o JobID,JobName,ReqMem,MaxRSS%15 | awk 'NR==1 {print $0, "MaxRSS(GB)"; next} \
     {val=$4; if(val ~ /K/) val=val/1048576; \
      else if(val ~ /M/) val=val/1024; \
      else if(val ~ /G/) val=val; \
      else val=0; \
      print $1,$2,$3,$4,val "G"}' | tail -25
```
When running slurm jobs, you should always make sure that you do not ask for more than you need that is good slurm behaviour.

Lets, download the stats.tsv.gz file and explore this in R on your local machine. 


### Taxonomic classification/profiling and DNA damage estimation - ngsLCA and metaDMG

Once done with the bam-filter for the single sample, lets run metaDMG before we dig into the specifics of the bam-filter output.
So let's run a loop over all files, that takes the files through, `filterBAM`, the lca algorithm, then fitting the damage using dfit and the merging the two output (aggregate) thus we end up with a taxa, with number of reads uniquely classified and the connected statistics such as, damage, gc, readlength etc. More on this later, we set this running so it can finish in the background while we take a look at the bam-filter stats file.

Lets make a log folder for the log files
```
mkdir logs
```

Make a new sample.list of the bam files you now have
```
ll PRI-TJPGK-CATN-*bam | awk '{print $9}' | cut -f1 -d. | uniq > sample.list
```


We first make a variable with the number of jobs we would like to run, using the sample.list here
```
N=$(wc -l < sample.list)
```

And then er set the number of jobs (arrays) in the sbatch command and execute  
```
sbatch --array=0-$((N-1)) /projects/course_3/data/day2/scripts/filter_damage_array.sh sample.list

```

Now **patience**, all jobs will now run for some time (You can always check them using your `sacct -u <KUID>` command), and in the meantime we can have an in detailed look at the `filterBAM` results from the single file `PRI-TJPGK-CATN-26-28.stats.1.tsv.gz`.

```
rsync -av <KUID>@mjolnirgate01fl:/projects/course_3/scratch/groupX/day2/PRI-TJPGK-CATN-26-28.stats.1.tsv.gz /path/to/your/Downloads/
```

You should now open the file in your preferred statistical tool, e.g. R, Rstudio, MatLab, etc. and do some data exploration. Think about ways to illustrate your data, especially the filters on the data you discussed above. That could be ani, n_reads, n_align, breadth, gini .... Maybe you can use gghighligt to show how your filters work on your entire data, or color the data by above and below your thresholds?
Notice if there are natural breaks and the data, or other features that might guide you in your filtering. Sometimes, I would rerun the filtering base on these statistics. 


## filterBAM statistics on all files

```
for file in  *.stats.tsv.gz ;  do echo "$file"; zcat "$file" | tail -n +2 | awk -v filename="$file" '{print filename "\t" $0}' >> bam-filter_stats.tmp ;  done
zcat  PRI-TJPGK-CATN-26-28.stats.tsv.gz | head -1 > bam-filter_header.tsv
cat bam-filter_header.tsv bam-filter_stats.tmp > bam-filter_stats.tsv
```

Lets view the output, but before we need to add, using nano, string "sample" to the first line before reference, and separate this with a tab. (ask Mikkel if in doubt)

```
module load visidata
visidata bam-filter_stats.tsv
```
Visidata is a nice way to view tables, you can even click the top menu. 
`Press q` to quit

```
rsync -av <KUID>@mjolnirgate01fl:/projects/course_3/scratch/groupX/day2/bam-filter_stats.tsv /path/to/your/Downloads/
```

Explore key statistics using R, make a few plots of the values that you find interesting/important


Lets fit the observations to the damage model in metaDMG (?ngsDMG?)


And lets aggregate (merge) the lca stats with the fitted stats


Now lets merge the aggregated results from metaDMG and do some damage plots
```
for file in  *.bdamage.gz.stat.gz ;  do echo "$file"; zcat "$file" | tail -n +2| awk -v filename="$file" '{print filename "\t" $0}' >> metadmg_data2.tsv ; done
head -1 *.bdamage.gz.stat.gz > metadmg_header.tsv
cat metadmg_header.tsv metadmg_data2.tsv > metadmg_data_final.tsv
```

```
rsync -av <KUID>@mjolnirgate01fl:/projects/course_3/scratch/groupX/day2/metadmg_data_final.tsv /path/to/your/Downloads/
```

We can now parse all our alignments for each read to a taxonomic classifier in this case we use [ngsLCA](https://github.com/miwipe/ngsLCA). But before this can be done ngsLCA assumes that the bam/sam files are sorted by readID. Therefore we flagged the option -N in bam-filter, which sorts the filtered bam by readID.

### ngsLCA a naive least common ancestor algorithm

The ngsLCA (next generation sequence Lowest Common Ancestor algorithm) toolkit includes two modules, ngsLCA main program and ngsLCA R package. The ngsLCA main program provides a fast and flexible taxonomic classification of DNA reads aligned to reference databases containing multiple organisms. The classification builds upon the NCBI taxonomy and performs a naïve lowest common ancestor assignment for reads with multiple alignments against different references. The command line tool outputs a text file in "lca" format. Normally we would download the NCBI taxonomy dump files simultaneously with the databases e.g. RefSeq https://www.ncbi.nlm.nih.gov/refseq/, NCBI genomes and nt to ensure overlap between versions. You can explore this after the course through guide https://github.com/miwipe/ngsLCA. In this tutorial we will use a subset of this database combined with a subset of microbial genomes from GTDB https://gtdb.ecogenomic.org/ that has been made compatible with the ncbi taxonomy. It is possible to use a set of custom reference genomes, but one needs to ensure that the accession number in the fasta header of the reference is linking to a taxid and so forth. and that all confines to the NCBI taxonomy format.

```
module load ngslca
```

Now let's call on ngsLCA
```
ngsLCA
```
this should results in ngsLCA print the version number and the command with options. Like:

	-> ngslca version: 0.9 (htslib: 1.22.1) build(Dec 15 2024 08:12:14)
	-> ./ngsLCA -names -nodes -acc2tax [-editdist[min/max] -simscore[low/high] -minmapq -discard] -bam 

OBS. Please note that the similarity can be set as an edit distance [-editdist[min/max]], i.e., number of mismatches between the read to reference genome, or as a similarity distance (average nucleotide identity - ANI) [-simscore[low/high]], i.e., percentage of mismatches between the read to reference genome. Edit distance can be a number between 0-10, while the similarity score is a number between 0-1. We have seen this ANI before, as a mean for filtering and as an example of how it is calculated from the bam. 

Please discuss in your group what could be a good set of options and note down why you have chosen these. Hint: the mapping quality of the

The ngsLCA algorithm has been implemented and is now continued inside another program we call metaDMG, so lets go to the environment 

```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=1 --mem=1G --time=00:05:00 /projects/course_3/data/ngsDMG/metaDMG-cpp/metaDMG-cpp lca
```

Now this should print near to identical command options as the ngsLCA command. If this works let's set metaDMG lca to run. 

```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=1 --mem=1G --time=00:05:00 /projects/course_3/data/ngsDMG/metaDMG-cpp/metaDMG-cpp lca -bam PRI-TJPGK-CATN-26-28.filtered.bam -names /projects/course_3/data/day1/taxonomy/names.dmp -nodes /projects/course_3/data/day1/taxonomy/nodes.dmp -acc2tax /projects/course_3/data/day1/taxonomy/acc2taxid.map.gz -weighttype 1 -fix_ncbi 0 -out PRI-TJPGK-CATN-26-28.filtered
```

Now make a list sorted by time and reversed to print the list of latest files created in the bottom. 

```
ls -ltrh
```

If ngsCLA has finished its run you will have a .lca.gz, .bdamage.gz, rlens.gz and .stat.gz the two first files are the per-read taxonomic classification and the nucleotide mismatch matrices for each of the references. While the lca.gz is the per-read classification, the other files are data output that is used downstream by metaDMG dfit and aggregate options in order to produce are merged summary of damage, gc-content, read lengths and like. 
So let's look at the log first.

```
more PRI-TJPGK-CATN-96-98.log 
```
If there were issues with finding accession numbers, from the reference genomes, that would be printed as an error here. And the read and its alignments will be ignored. 

Now let's have a look at your taxonomic profile for the sample, but zcat'ing the lca output. 

```
zcat PRI-TJPGK-CATN-26-28.filtered.lca.gz | head -40
```

This output contains per-read classification and each line is a unique read with its own classification. You can have a look at the .lca file format [here](https://github.com/miwipe/ngsLCA#the-output-file-lca-format). Now this is simple text manipulation that will allow you to parse the profile and to further plot this in R or however you usually visualize your data.

Try cutting out the species names
```
zcat PRI-TJPGK-CATN-26-28.filtered.lca.gz | cut -f 8 -d: | head -40
```

Try cutting out the taxonomic names of lowest taxonomic level each read has been classified to, sort them and count how many reads was classified to each.
```
zcat PRI-TJPGK-CATN-26-28.filtered.lca.gz | tail -n +3 | cut -f 12 -d: | sort | uniq -c
```

Do you know any of these? Let's check the willow family "Salicaceae", using grep. 

```
zcat PRI-TJPGK-CATN-26-28.filtered.lca.gz | grep 'Salicaceae' | head -10
```
Note, that the reads here are classified at different taxonomic levels.
We can also grep out the metazoan e.g. animals.

```
zcat PRI-TJPGK-CATN-26-28.filtered.lca.gz | grep 'Metazoa' | cut -f 14 -d: | sort | uniq -c

```
that looks like this
```
zcat PRI-TJPGK-CATN-26-28.filtered.lca.gz | grep 'Metazoa' | cut -f 14 -d: | sort | uniq -c
   6787 "c__Mammalia"
    125 "f__Elephantidae"
   2344 "f__Hominidae"
      3 "g__Loxodonta"
      3 "k__Metazoa"
    907 "l__Opisthokonta"
    333 "o__Proboscidea"
    560 "p__Chordata"
```

What does this tell you? Do you know these taxonomic levels? If not perhaps try and google it? You can also use other resources like [gbif.org](https://www.gbif.org/) to check for plant and animal geographical distributions. 

Now we don't know if all these taxa are ancient or not, just that the reads are unique to the given level, within the similarity thresholds set. But to do the mapDamage exercise for each of these 505 species in this sample (and that is a low count compared to what you can classify in a given sample) would take a lot of time, first finding, downloading, indexing, mapping the uniquely classified reads to each corresponding genomes will take a looooooooong time. And then you will need to do this for all your samples, just to filter away taxa that show now damage, DNA fragmentation or have too few reads for this ancient DNA authentication. 

## Plotting general statistics on the nature of the data from the lca output in R.

Let's first start a shell on the allocated server
```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=6 --mem=50G --time=02:00:00 --pty bash
```

First we create and add header to a new file
```
echo "ID,Readlength,Count" > long_table.csv
```
# Loop over all lca.gz files and extract read length counts
```
for file in *lca.gz
do
    # Extract the sample ID from the filename
    id=$(basename "$file" .filtered.lca.gz)

    # Extract, sort, and count read lengths, then append to CSV
    zcat "$file" | tail -n +3 | cut -f 3 | sort | uniq -c | sed 1d | \
    awk -v id="$id" '{print id "," $2 "," $1}' >> long_table.csv
done
```
```
rsync -av <KUID>@mjolnirgate01fl:/projects/course_3/scratch/npl206/day2 /path/to/your/downloads_folder/
```
Then we download the table, use the rsync -av command above, but change the file you are downloading. 

Then in your R / Rstudio you can plot the data in any way you want, but there is an example below (OBS this is to be used in R/Rstudio)
```
# Load necessary library
library(ggplot2)

# Read the combined table, remember to check that the path points to the long_table.csv file. 
data <- read.csv("long_table.csv", header = TRUE,
                 col.names = c("ID", "Readlength", "Count"))

# Remove any rows with missing values
data <- na.omit(data)

# Make a scatter plot of read length distributions
myplot <- ggplot(data, aes(x = Readlength, y = Count)) +
  geom_point(alpha = 0.6) +
  facet_wrap(~ID, ncol = 2, scales = "free_y") +
  theme_minimal() +
  labs(title = "Read Length Distributions by Sample",
       x = "Read length",
       y = "Read count")
myfile
# Save to file
ggsave("readlength_distributionTotal.pdf", myplot, width = 20, height = 20)
```

No go back to Mjolnir and the terminal. The plor can also be done per superkingdom or which taxonomic level you want. But then we need to do below, and then download this new long_table2.csv file (OBS will take 5 minutes or so).

# Create a CSV file with a header
```
echo "ID,Category,Readlength,Count" > long_table2.csv

for file in *lca.gz
do
    # Extract the sample ID from the filename
    id=$(basename "$file" .filtered.lca.gz)

    # Extract counts by kingdom and append to separate category files
    zcat "$file" | grep -e 'Archaea' | cut -f 3 | sort -n | uniq -c | sed 1d | \
        awk -v id="$id" '{print id "," "Archaea" "," $2 "," $1 }' >> Archaea_long_table.csv

    zcat "$file" | grep -e 'Bacteria' -e 'bacteria' | cut -f 3 | sort -n | uniq -c | sed 1d | \
        awk -v id="$id" '{print id "," "Bacteria" "," $2 "," $1 }' >> Bacteria_long_table.csv

    zcat "$file" | grep -e 'Viridiplantae' | cut -f 3 | sort -n | uniq -c | sed 1d | \
        awk -v id="$id" '{print id "," "Viridiplantae" "," $2 "," $1 }' >> Viridiplantae_long_table.csv

    zcat "$file" | grep -e 'Virus' | cut -f 3 | sort -n | uniq -c | sed 1d | \
        awk -v id="$id" '{print id "," "Virus" "," $2 "," $1 }' >> Virus_long_table.csv

    zcat "$file" | grep -e 'Metazoa' | cut -f 3 | sort -n | uniq -c | sed 1d | \
        awk -v id="$id" '{print id "," "Metazoa" "," $2 "," $1 }' >> Metazoa_long_table.csv
done
```
# Merge all category-specific files into one long table
```
cat Archaea_long_table.csv Bacteria_long_table.csv Viridiplantae_long_table.csv Virus_long_table.csv Metazoa_long_table.csv >> long_table2.csv
```

Then we download the table, use the rsync -av command above, but change the file you are downloading. and plot is in R. Example:

```
# Load libraries
library(ggplot2)
library(viridisLite)

# Read combined table
data <- read.csv("long_table2.csv", header = TRUE,
                 col.names = c("ID", "Category", "Readlength", "Count"))

# Clean missing values if any
data <- na.omit(data)

# Plot per-category read length distribution
plot2 <- ggplot(data, aes(x = Readlength, y = Count, fill = Category)) +
  geom_area(alpha = 0.8) +
  scale_fill_viridis_d() +
  facet_wrap(~ID, scales = "free_y", ncol = 2) +
  theme_minimal() +
  labs(
    title = "Read Length Distribution by Category",
    x = "Read Length",
    y = "Count"
  ) +
  theme(plot.title = element_text(hjust = 0.5))

plot2
# Save to file
ggsave("readlength_distributionPerKingdom.pdf", plot, width = 13, height = 20)
```


# metaDMG Taxonomic profiling and DNA damage estimation 

Estimating DNA damage across the taxonomy in a metagenome using `metaDMG` consists of three steps:
(1) assign reads to taxa (LCA classification),
(2) fit DNA damage patterns for authenticity checks,
(3) aggregate results into a combined summary.


### Step 1: Run Lowest Common Ancestor (LCA) classification.  
This step assigns sequencing reads from the BAM file to taxa, using NCBI taxonomy (names, nodes, and accession-to-taxid mapping). It filters based on sequence similarity scores and outputs taxonomic assignments.  
Below are examples of how to run metaDMG-cpp manually, but remember we already have run all steps on all samples in the bash script executed earlier. 

```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=5 --mem=80G --time=00:30:00 \
/projects/course_3/data/ngsDMG/metaDMG-cpp/metaDMG-cpp lca \
  --names /projects/course_3/data/day4/taxonomy/names.dmp \
  --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
  --acc2tax /projects/course_3/data/day1/taxonomy/acc2taxid.map2.gz \
  --sim_score_low 0.95 --sim_score_high 1.0 \
  --how_many 30 --weight_type 1 --fix_ncbi 0 --threads 4 \
  --bam PRI-TJPGK-CATN-26-28.filtered.bam \
  --out_prefix PRI-TJPGK-CATN-26-28.filtered \
  --names /projects/course_3/data/day4/taxonomy/names.dmp \
  --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
  --acc2tax /projects/course_3/data/day1/taxonomy/acc2taxid.map2.gz \
  --lca_rank species
```

### Step 2: Fit DNA damage patterns (dfit).  
This step models characteristic ancient DNA damage (e.g., C→T and G→A substitutions). It helps evaluate authenticity of sequences and provides statistical fits.  
```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=5 --mem=80G --time=00:30:00 \
/projects/course_3/data/ngsDMG/metaDMG-cpp/metaDMG-cpp dfit \
  PRI-TJPGK-CATN-26-28.filtered.bdamage.gz \
  --showfits 2 --nopt 10 --lib ds \
  --out PRI-TJPGK-CATN-26-28.filtered \
  --names /projects/course_3/data/day4/taxonomy/names.dmp \
  --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
  --threads 4
```

### Step 3: Aggregate results.  
This combines outputs from the LCA classification and the DNA damage fitting. The result is a summary that links taxonomic assignments with DNA authenticity evidence. 

``` 
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=5 --mem=80G --time=00:30:00 \
/projects/course_3/data/ngsDMG/metaDMG-cpp/metaDMG-cpp aggregate \
  PRI-TJPGK-CATN-26-28.filtered.bdamage.gz \
  --names /projects/course_3/data/day4/taxonomy/names.dmp \
  --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
  --lcastat PRI-TJPGK-CATN-26-28.filtered.stat.gz \
  --dfit PRI-TJPGK-CATN-26-28.filtered.dfit.gz
```

Lets make a merged output we can play with in R, OBS, remember to edit the header in the course_data.tsv file.

```
for f in *filtered.bdamage.gz.stat.gz; do zcat "$f" | grep -v 'taxid' | awk -v fname="$f" -v OFS="\t" '{print fname, $0}' >> data_course_data.tsv; done
zcat PRI-TJPGK-CATN-160-162.filtered.bdamage.gz.stat.gz | head -1 | awk -v OFS="\t" '{print "label", $0}' > header.tmp
cat header.tmp data_course_data.tsv > course_data.tsv
```

Download the course_data.tsv file locally. 

An Rscript example can be found here as a suggestion /projects/course_3/data/day2/scripts/aeGonmics_Euks20024.R  

```
more /projects/course_3/data/day2/scripts/aeGonmics_Euks20024.R 
``` 

you will need to download all Rscripts in from this folder, the aeGonmics_Euks20024.R needs these other scripts to make the plots, please update the paths to these scripts when going through aeGonmics_Euks20024.R. 

```
rsync -av <KUID>@mjolnirgate01fl:/projects/course_3/data/day2/scripts/* /path/to/your/downloads_folder/

```

In addition,  Prof. Eoghan Ó Muircheartaigh came back to me he now sent us the metadata related to the samples and site have a look and also lets dowload this too and use it in our plots `/projects/course_3/data/day1/metadata/metadata.tsv`.



# quicksand and kallisto analysis

Unfortunately we couldn't get quicksand to run on the virtual machines, so I ran quicksand on the test samples and then copied the output to `/projects/course_3/data/day3/results/quicksand/`.

## activate environments, etc

```
module load kallisto
kallisto --version

qsdir=/projects/course_3/data/day3/results/quicksand
refdir=/projects/course_3/data/day3/db/refseq_mtdna_genomes_byfam

ls $qsdir
ls $refdir | head

find $qsdir | head

```

## Refseq mtDNA genomes

Refseq mtDNA genomes are in $refdir, organized by Family.

Quicksand output is also organized by Family:

```
ls $qsdir/out
```


## look at the quicksand final_report.tsv
```
less -S $qsdir/final_report.tsv

awk 'NR == 1 || ($22 == "++" && $24 > 500)' $qsdir/final_report.tsv | less
```


## get the ancient families with at least 500 reads

```
ancient_fams=$(awk '$22 == "++" && $24 > 500' $qsdir/final_report.tsv | cut -f11)
echo $ancient_fams
```



## Do kallisto analysis on only the ancient families

```
mkdir -p /projects/course_3/scratch/groupX/day2/kal
cd /projects/course_3/scratch/groupX/day2/kal
```


## get the quicksand extracted reads for each ancient family

```
for fam in $ancient_fams ; do
   b=$qsdir/out/$fam/1-extracted/PRI-TJPGK-CATN-26-28.fq_extractedReads-$fam.bam
   samtools fastq $b | gzip -c > $fam.reads.fq.gz
done
```


## make sure we have the concatenated refs
```
for fam in $ancient_fams ; do
   ls $refdir/$fam.fasta.gz
   zcat $refdir/$fam.fasta.gz | grep -c '>'
done
```

## make a kallisto index for the ancient families
```
for fam in $ancient_fams ; do
   ls $refdir/$fam.fasta.gz
   kallisto index -i $fam.k21.idx -k21 $refdir/$fam.fasta.gz
done
```


## quantify the read counts per family
```
for fam in $ancient_fams ; do
   kallisto quant -o $fam.kal --single -l50 -s10 -i $fam.k21.idx $fam.reads.fq.gz
done
```

## look at the top hits


```
sort -k5,5nr Hominidae.kal/abundance.tsv
```

## Top 10 hits from each family

```
for fam in $ancient_fams ; do
   echo
   echo $fam
   sort -k5,5nr $fam.kal/abundance.tsv | awk '{print $4, $1}' | head
done
```


## Let's try to get further down in the human mtDNA tree!


```
kallisto index -i hominin_mtdna.noest.fa.k21.idx -k21 $refdir/../hominin_mtdna.noest.fa

kallisto quant -o hominin_mtdna.noest.kal --single -l50 -s10 -i hominin_mtdna.noest.fa.k21.idx Hominidae.reads.fq.gz
```





# Further authentication steps

Now that we have produced/found out likely ancient dataset for taxa showing damage with mean read length > 35 and also verified a few animal taxa in the profiles we could go back and use the Rscripts for the read length plotting we used yesterday and replace the overall super kingdoms with taxa that would be interesting and or necessary to have further verifications for. 

## OBS needs reporting of the finding above and extraction of the reads for depth of coverage and phylo placement.


```
conda activate env1
```

Nuclear and mito genomes can be downloaded from any source here we use [NCBI](https://www.ncbi.nlm.nih.gov/nuccore/MF770243.1?report=fasta). 

Now lets check the accession number/ID in the header of the fasta
```
head -1 MF770243.1.fa
```

And then check that the accession to taxid matches in the ncbi taxonomy 
```
zgrep MF770243 ../../../data/shared/taxonomy/acc2taxid.map.gz
```
Now the third column is the taxid, let's double check on ncbi what species this taxid belongs to [NCBI taxonomy id](https://www.ncbi.nlm.nih.gov/Taxonomy/TaxIdentifier/tax_identifier.cgi). Is this correct? If so, then let's map the reads up against it, but first we build a new small database to map against it. 

index the genome
```
bowtie2-build MF770243.1.fa MF770243.1.fa

```
map reads againt it
```
for file in *vs.fq.gz
do
bowtie2 -U ../PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz -x NC_001941.1.fa --no-unal --threads 5 | samtools view -bS - > PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.bam 
done &> ovis_map.log

```
Lets check depth of each position
```
samtools depth PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.sort.bam
```
we can now cut out the coverage per position
```
samtools depth PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.sort.bam | cut -f3
```

```
samtools depth PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.sort.bam | cut -f3 | datamash mean 1
```
if you forget to set the -a option the depth it will be depth per covered base, which is the correct way to report this.

```
samtools depth -a PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.sort.bam | cut -f3 | datamash mean 1
```



