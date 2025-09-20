# Small data exercise 
Exercise 1 and 2 are found in slides.

The main conclusion from day one exercise is the large group exercise at the bottom of this page (starting at Exercise 8). This, however, takes too long to run in a classroom setting. Therefore, all exercises prior to the group exercise are based on two very small (simulated) test files that mimic the characteristics of modern and ancient DNA.

Solution or example commands can be found here:
https://docs.google.com/document/d/1OcXQVS-ZC_86BIoVgEWlEC0Tgnwu1gW7kKrADj7Y2Mo/edit?usp=sharing

The sequencing files you will need to map are single-end NGS data two different pathogens.

In this part you are given two compressed FASTQ files in the directory course/data/day1

One of these files is ancient, and one is modern. They are both reads from the pathogen <i>Pseudomonas aeruginosa</i> (reference genome fasta: paeruginosa.fasta.gz)

~~~bash
inspector.fastq.gz
barnaby.fastq.gz 
~~~

The goal is to ascertain which of the files (Inspector or Barnaby) belongs to the modern or ancient sample. For this exercise, you can look at the computer exercises from part1 and part2 for inspirations 

## Exercise 3:

1. Find the data folder and copy it to your directory
 ```bash
 cp -r ~/course/data/day1/* .
 ```

2. What is in the folder?
```bash
ls ~/course/data/day1/* .
```

3. What are the sizes of the files in the folder?
```bash
du -sk ~/course/data/day1/*
```

4. Validate that you have copied the data to your folder

```bash
pwd
ls -l
```

## Exercise 4:

Note that for the following exercises the commands are examples, you will need to change the file names to suit your FASTQs, and run each command twice (one for each file). 

1. Figure out how many lines and how many reads the FASTQ files contain
```bash
zcat file.fastq.gz | wc -l
```

```bash
zcat file.fastq.gz | awk '{s++}END{print s/4}'
```
 
2. Perform, using fastp, adapter trimming on the provided sample sequence files. Make sure to discard reads under 30 bp (-l parameter).
```bash
fastp -i file.fastq.gz -o file.trimmed.fastq -l 30
```

3. What are the output files?
```bash
ls . 
``` 

4. How many reads do the trimmed files contain?
```bash
cat file.trimmed.fastq|awk '{s++}END{print s/4}'
```

5. What adapter sequences were detected? (look at the fastp output)

6. How many reads did not pass the filter, and why? (fastp output)

7. What is the average read length of the trimmed files?
```bash
cat file.trimmed.fastq | awk 'NR%4==2{sum+=length($0)}END{print sum/(NR/4)}'
``` 

a. as loop

```bash
for i in *.gz
do
echo ${i}
zcat ${i} | awk '{s++}END{print s/4}'
done
```

## Exercise 5 
1. Let us start by indexing the fasta

```bash
bowtie2-build reference.fasta.gz bw2index
```
What files are generated?

2. Start to map the data
```bash
bowtie2 -x bw2index -U file.trimmed.gz -S output.sam
``` 


```bash
##or step1 and step2 if we are using bwa
bwa index reference.fasta.gz
bwa aln -t 5 reference.fasta.gz file.trimmed.fastq > file.trimmed.sai 
bwa samse reference.fasta.gz file.trimmed.sai file.trimmed.fastq > file.trimmed.sam
``` 

 
3. Convert the sam files to bam
```bash
samtools view file.trimmed.sam -b > file.trimmed.bam
```

4. Which files are bigger, the sam files or the bam files?
```bash
ls -l .
``` 

5. Visually inspect the first 10 reads of a bam file
```bash
samtools view file.trimmed.bam | head
```

6. Sort the bam files
 ```bash
 samtools sort file.trimmed.bam -o file.trimmed.sorted.bam
 ```

7. How many reads do the bam files contain?
 ```bash
 samtools view -c file.trimmed.sorted.bam
 ```
 
 
## Exercise 6 

1. How many unmapped reads are there in both bams? 
 ```bash
 samtools flagstat file.trimmed.sorted.bam
 ```

2. Remove unmapped reads and reads with mapping quality less than 30
 ```bash
 samtools view -b -F4 -q 30 file.trimmed.sorted.bam > file.filtered.bam
 ```

3. How many reads were removed during filtering? (Compare output of exercise 6.1 and below command)
 ```bash
 samtools view -c file.filtered.bam
 ```

4. Remove duplicate reads
 ```bash
 samtools rmdup -s file.filtered.bam file.filtered.rmdup.bam
 ```

5. How many reads were duplicates?
 ```bash
 samtools view -c file.filtered.rmdup.bam 
 ```

6. Get the average length of the remaining reads
 ``` 
 samtools view file.filtered.rmdup.bam | awk '{print length($10)}' | datamash mean 1 
 ```

## Exercise 7

1. Index the bam files
 ```bash
 samtools index file.filtered.rmdup.bam
 ```

2. Run mapDamage
 ```bash
 mapDamage -i file.filtered.rmdup.bam -r paeruginosa.fasta.gz --no-stats
 ```

3. Look at the plots 

# Competitive mapping, quality controlled reads. (The Holi pipeline setp-by-step) 
Go to your working directory (wdir) and make a new folder called mapping

```
cd /projects/course_3/scratch/<KUID>
mkdir day1
cd day1
```
Make a symbolic link to one of the fastq files

```
ln -s /projects/course_3/data/day1/fastq/PRI-TJPGK-CATN-26-28.fq.gz .
ls -lh
```
(hint, to unlink it do `unlink PRI-TJPGK-CATN-26-28.fq.gz`)

Let's check how the file looks to verify that it is a fastq file and that the file in fact have been trimmed. 

```
zcat PRI-TJPGK-CATN-26-28.fq.gz | head -40
```
This prints the first 40 lines of the file to stdout. You might notice that all sequences are identical length. This is because the data has not been trimmed for adapter sequences.

## let's trim the adapters
We first load the module (programme) we need
``` 
module load fastp
```
Then lets call for the help page to find the usage information
```
fastp --help
```

Can you find the options in the page, what are the options doing? 
```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=2 --mem=30G --time=00:15:00 fastp -i PRI-TJPGK-CATN-26-28.fq.gz -o PRI-TJPGK-CATN-26-28.trim.fq.gz -D --dup_calc_accuracy 5 -g -x -q 30 -e 25 -l 30 -y -p -h PRI-TJPGK-CATN-26-28.fastp.report.html -w 2
```
Besides from trimming the adapters, 
## remove of duplicates using [vsearch](https://github.com/torognes/vsearch) and filter sequences shorter than 30Bp
```
vsearch --help
```
After viewing the options try and run the test.fq
```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=2 --mem=30G --time=00:15:00 vsearch --fastx_uniques PRI-TJPGK-CATN-26-28.trim.fq.gz --fastqout PRI-TJPGK-CATN-26-28.vs.fq --minseqlength 30 --strand both
```
and we zip the file to compress the size. It is always good practice to compress your files when possible.
```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=2 --mem=30G --time=00:15:00 gzip PRI-TJPGK-CATN-26-28.vs.fq
```
We can now check that the read count has changed in the files by simply counting the lines in each file

```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=1 zcat PRI-TJPGK-CATN-26-28.trim.fq.gz | wc -l
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=1 zcat PRI-TJPGK-CATN-26-28.vs.fq.gz | wc -l
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=1 zcat PRI-TJPGK-CATN-26-28.fq.gz | wc -l
```

## Read length distribution of the raw data how does it look.
```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=1 zcat PRI-TJPGK-CATN-26-28.vs.fq.gz | awk '{if(NR%4==2) print length($1)}' | sort -n | uniq -c > PRI-TJPGK-CATN-26-28.vs.fq.gz.read_length.txt
```
Now view this file in the terminal using `more` or `cat` or a text editor (`nano`).

You can also use the command below to view the distribution more graphically by copy and pasting the following command.

```
awk '
{ c[$2]=$1; if ($1>max) max=$1 }                 # c[length]=count
END {
  for (l=30; l<=80; l++) if (l in c) {
    n = int((c[l]/max)*60)                        # scale to 60 chars wide
    printf "%4d | ", l
    for (i=0;i<n;i++) printf "#"
    printf " %d\n", c[l]
  }
}' PRI-TJPGK-CATN-26-28.vs.fq.gz.read_length.txt
```

If you want to download the read length file(s) to your local computer so you can work with them in R or another program, you can use rsync. For example:

```
rsync -av <KUID>@mjolnirgate01fl:/projects/course_3/scratch/<KUID>/*.read_length.txt /path/to/your/folder/
```

In this command, replace `<KUID>` with your user ID on the cluster, and replace `/path/to/your/folder/` with the destination folder on your local machine.

The wildcard `*` ensures that all files ending with `.read_length.txt` are copied from the remote directory to your local directory.

If you want to upload files from your local machine back to the cluster, you simply reverse the order of the paths. For example:

```
rsync -av /path/to/your/folder/*.read_length.txt <KUID>@mjolnirgate01fl:/projects/course_3/scratch/<KUID>/
```

## Competitive mapping

Once your reads have been quality-checked, the next step is to align them to a reference database. This stage is critical because both the choice of alignment tool and the database itself strongly influence the accuracy and sensitivity of your results.

Two of the most widely used aligners are `Bowtie2` and `BWA`. `Bowtie2` is fast and memory-efficient, making it well suited for mapping short reads when speed is important. `BWA`, on the other hand, is highly versatile and accurate, offering different modes optimized for different read types and experimental setups. Both tools serve the same general purpose of mapping short DNA reads to a reference genome, but the best choice depends on the specific needs of your project. However, `Bowtie2` has a vital option that `BWA` lacks, it allows for parsing multiple alignments per read, which makes it ideal for competitive mapping.

Instead of alignment, some workflows rely on k-mer–based classification tools such as `Kraken2`, `Kraken-Uniq`, and `Kaiju`. These are extremely fast and perform well for assigning taxonomic labels to DNA sequences, but they typically sacrifice accuracy and are limited to classification rather than providing detailed alignment information.

In this tutorial, the focus is on `Bowtie2`. The main reason is that ancient environmental DNA often consists of very short molecules, sometimes only 30–100 base pairs long. Bowtie2’s default end-to-end alignment mode is particularly suitable for handling such fragments. Another advantage is that Bowtie2 allows a single read to align to multiple references, a feature not offered by BWA. This flexibility is important because conserved genomic regions across different species can recruit identical reads. Under default mapper settings these reads usually receive low mapping quality and are filtered out, but in the context of environmental DNA analysis they may still hold valuable taxonomic information.

**Equally important is the choice of database**. The database largely determines how specific and sensitive your analysis will be. A large or complex database increases sensitivity but can slow the process down, while a smaller one may miss real matches. In practice, there is always a trade-off between speed, sensitivity, and specificity, and the optimal balance depends on the goals of your study. 

### Choose your groups working dir for the assignment
cd ~/projects/course_3/scratch/groupX

### Link the 6 sequencing files provided for Prof. Brown’s samples
ln -s ~/projects/course_3/data/day1/fastq/*fq.gz .


Let's first test that the command works

```
module load bowtie2 samtools   
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=5 --mem=50G --time=00:15:00 bowtie2 --threads 5 -k 100 -x ~/projects/course_3/data/day1/db/aegenomics.db3 -U fastq/PRI-TJPGK-CATN-26-28.vs.fq.gz --no-unal | samtools view -bS - > PRI-TJPGK-CATN-26-28.bam
```

It should now print something like this to stdout
```
3667390 reads; of these:
  3667390 (100.00%) were unpaired; of these:
    3471919 (94.67%) aligned 0 times
    87358 (2.38%) aligned exactly 1 time
    108113 (2.95%) aligned >1 times
5.33% overall alignment rate
```
Before moving on to the group assignment, take a moment to reflect on these mapping statistics. What do they tell you about the data and the overall alignment rate?

Hint: In metagenomic datasets, what would you expect to align to a reference genome database, would this be high or is it natural to see only a small fraction mapping? And why?

# Group assignment 

## Mapping your data

Now with the knowledge you have obtained in today's exercises please pair up in your groups and begin by
1. draw an outline of a workflow for each step in which you plan to process the 6 samples from Prof. Brown. 
2. for each step discuss with your group members which parameters to set and write down the arguments for selecting these. 
3. if time permits you could also add the read length extraction and even a plot perhaps? 

If you are comfortable with it you are welcome to make a loop that trims, deduplicates and maps all reads in all samples. But you can also find a bash script that will do the job `/projects/course_3/data/day1/scripts/`. 

Let's get the jobs in queue, but before you copy paste below command please change the group folder path to point it at you folder with the link to your fastq's

First we make a list of the sample names excluding extensions

```
ll PRI-TJPGK-CATN-*fq.gz | awk '{print $9}' | cut -f1 -d. | uniq > sample.list
```
Next we set the bash script running. 
```
sbatch --chdir=/projects/course_3/scratch/<groupX>/day1 --array=0-$(($(wc -l < sample.list)-1)) /projects/course_3/data/day1/scripts/trim_dedupe_map_array.sh
```

### Monitoring your jobs in SLURM

Once you submit a job with `sbatch`, SLURM gives you a `JobID` (e.g. 40202932). You can then use a few commands to check on it:

1. See your jobs in the queue
```
squeue -u <KU-ID>
```
This shows all jobs you own, with their JobIDs, names, state (PD = pending, R = running), and time used.

To see just one job:
```
squeue -j <JobID>
```
2. See details of a specific job
```
scontrol show job <JobID>
```

This prints all information SLURM has about the job: requested resources, working directory, reason if it’s pending, etc.

3. Check job history (including completed/failed jobs)
```
sacct -j <JobID>
```
This shows the final state (e.g. COMPLETED, FAILED, CANCELLED), the exit code, and runtime.

To see all your jobs today:
```
sacct -u <KU-ID> --starttime=00:00
```

4. Check log files

Remember that your batch script writes output (stdout) and error (stderr) into the log files defined by:
```
#SBATCH -o logs/myjob_%A_%a.out
#SBATCH -e logs/myjob_%A_%a.err
```

So you can read them with:
```
ls -lh logs/
tail -n 20 logs/myjob_<JobID>_<TaskID>.out
less logs/myjob_<JobID>_<TaskID>.err
```

Now slurm will distribute the jobs, queue them and execute them once their turn and ressources are available. 