# Introduction to Running Jobs on Mjolnir (Slurm)

**What is Mjølnir?**

Mjølnir is a computing cluster funded by a consortium of principal investigators affiliated with the Globe Institute at the University of Copenhagen. Access to Mjolnir is restricted to employees or collaborators associated with these PIs.

Mjölnir (or Mjolnir for non-Danish keyboards) derives its name from the legendary hammer wielded by the Norse god Thor in Norse mythology. It serves not only as a formidable weapon but also as a divine tool for bestowing blessings.

We chose to name our HPC infrastructure "Mjolnir" as we will be using Mjolnir to hammer vast amounts of big data, effectively address even the smallest research inquiries through powerful computational analysis.

Mjolnir boasts an expansive and continually expanding collection of software and scientific tools, with over 1,000 currently installed and accessible. If a user needs specific tools or databases not yet present on Mjolnir, we strive to accommodate their requests by making them available whenever possible.

This guide introduces the most basic Slurm commands you need to run and manage jobs on the **Mjolnir** cluster.

**What is Slurm and why is it useful?**

Slurm is an open-source workload manager that is widely used on high-performance computing (HPC) clusters. Its main job is to decide how the cluster’s resources—such as CPUs, memory, and GPUs—are shared fairly and efficiently among many users. With Slurm, researchers can run both quick interactive commands and larger, long-running batch jobs in a structured way. It also comes with tools for monitoring jobs, checking resource usage, and cancelling tasks if needed. This makes Slurm especially valuable because it allows multiple users to work on the same powerful system without conflicts, ensuring that the cluster is used effectively and everyone gets a fair share of computing power.

Basic help/info about Mjonir https://mjolnirucph-help.freshdesk.com/support/home

## Connecting to Mjolnir
To connect to Mjolnir, a connection to the KU-IT VPN is required using Cisco AnyConnect.

There is no exception to this. 

Due to special customization of the software, you can only use Cisco AnyConnect which has to be downloaded from https://vpn.ku.dk. Versions downloaded from other websites or used previously at other institutions will not work. Here you find a link to installation of the VPN https://kunet.ku.dk/employee-guide/ITvejl/VPN%20-%20installation%20.pdf (please note you need a valid KU-ID and password).

Your username is you KU-ID and the associated password.

Unfortunately, we can't help you with problems related to VPN.

Login is only possible when connected to the KU-VPN using Cisco AnyConnect. After you have successfully connected to the VPN, launch your favorite terminal application and type:
```
ssh <KU-ID>@mjolnirgate.unicph.domain # example: ssh npl207@mjolnirgate.unicph.domain 
```
The password here is the one associated with your KU-ID. 
OBS remember to replace <KU-ID> with your own KU user ID. Your password is the same password you have associated with your KU-ID.

Once successful, you enter the one entrance to Mjolnir called **mjolnirgate**. This is a DNS pointing to a physical server (mjolnirgate01fl) and several virtual servers serving as backup. **No heavy computation is allowed** at the resulting login node, neither physical nor virtual server. All computation has to be submitted to the SLURM queue. Only rsync, sftp, editing data, moving data, or similar, is allowed.

For any problems with KU VPN, please go to https://kunet.ku.dk/employee-guide/Pages/IT/Remote-access.aspx or contact KU-IT.  KU-IT contact information can be located here: https://about.ku.dk/organisation/administration/it/

---

## Course folders and data 

This guide explains how to navigate the filesystem, create job scripts, and submit them on the cluster.


### Navigating the Filesystem


Before running or creating jobs, it’s important to work in the correct folder.

Go to the working folder (scratch space):

```
cd /projects/course_3/scratch/
```  

## Creating a personal folder

Let's create a personal folder for you, using `mkdir` and naming it your kuid
```
cd /projects/course_3/scratch/
mkdir <KUID> 
```
and let's change directory to it
```
cd /projects/course_3/scratch/<KUID>
```

**This is where you should always do your work. It is your “scratch” directory where you can create and run files.**


Throughout the course all material needed can be found here:
```
/projects/course_3/data/
```  
You should not and cannot modify files in data/, but you can copy/link them to your scratch directory if needed.

| Command      |  Action                                          |
|---------------------------------|-------------------------------|
| pwd          |  shows your current directory (folder path)      |
| ls           |  lists files and folders in the current directory|
| cd folder/   |  change into a folder                            |
| cd ..        |  tree-like overview of files and folders         |
| tree         |  go one level up                                 |
| mkdir        |  make a directory                                |
| ln -s        |  create a symbolic link to a file                |

Visual overview with tree:
```
tree /projects/course_3/data/
```
This gives a tree-like overview of files and folders, like this.

/projects/course_3/data/
|-- euka_dir
|   |-- down_data.sh
|   |-- euka_db.bins
|   |-- euka_db.clade
|   |-- euka_db.dist
|   |-- euka_db.gbwt
|   |-- euka_db.gfa
|   |-- euka_db.gg
|   |-- euka_db.giraffe.gbz
|   |-- euka_db.min
|   |-- euka_db.og
|   |-- euka_db.ry
|   |-- euka_db.snarls
|   |-- euka_db.vg
|   `-- slurm-40199662.out
`-- soibean_dir
    |-- down_data.sh
    |-- make_graph_files.sh
    |-- slurm-40199684.out
    |-- soibean_db.baseFreq
    |-- soibean_db.bins
    |-- soibean_db.clade
    |-- soibean_db.dist
    |-- soibean_db.gbwt
    |-- soibean_db.gfa
    |-- soibean_db.gg
    |-- soibean_db.min
    |-- soibean_db.og
    |-- soibean_db.snarls
    |-- soibean_db.vg
    |-- soibeanPlots.R
    `-- soibean.yml

```
We are all set now, lets look at how to use the server and slurm system:

## Submitting Jobs Example

Now lets try and submit a simple job following the steps below:

### `srun`
`srun` is used to run a command directly on the compute nodes. This is useful for interactive or quick jobs.

Simple Example:
```
srun --time=00:10:00 --ntasks=1 hostname
```
--time=00:10:00 : run for max 10 minutes
--ntasks=1 : request 1 task (CPU core)
hostname : the command to run (here it prints the machine name)

Interactive Session Example (open a shell on a compute node):
```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=2 --mem=5G --time=01:00:00 --pty bash
```
-A teaching : tells the system "charge this job to the teaching account."
--reservation=aeGenomics2025 : ensures the job runs inside the reserved resources for the course.
--pty bash : start an interactive bash shell on a compute node

Useful when you want to test commands before putting them into a job script
### `sbatch`
`sbatch` is used to submit jobs via a script. This is the most common way to run longer or more complex jobs.

### Let's create a job script (job.sh)

For _**longer or more complex jobs**_, you’ll use `sbatch`. First, create the script file.
We’ll use `nano`, which is one of the simplest command-line text editors in Linux. When you open it, the screen becomes an editor where you can type or paste text. At the bottom of the screen, nano shows shortcuts like ^X (exit), ^O (save). Here, ^ means the Ctrl key.

Open a new file with nano:
```
nano job.sh
```
Example job script (job.sh), copy the text and paste it into nano (in the terminal):

```
#!/bin/bash
#SBATCH -A teaching
#SBATCH --reservation=aeGenomics2025
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:01:00
#SBATCH --job-name=my_job
#SBATCH --output=output_log.txt

echo "Hello from Mjolnir!"
```

To save and exit nano do:

`Press Ctrl+O, then Enter`

`Press Ctrl+X to exit`


Submit it with:
```bash
sbatch --time=00:05:00 --cpus-per-task=1 --ntasks=1 --mem=1G job.sh
```

Now lets check the output_log.txt 

```
more output_hello_log.txt 
```
`it should now contain 
[<KUID>@mjolnirgate01fl ~]$ more output_log.txt 
Hello from Mjolnir!`



---

## Monitoring and Controlling Jobs

### `squeue` (or `sjob` if available on Mjolnir)
Shows the jobs in the queue.
```bash
squeue -u <KU-ID>
```
- `-u <KU-ID>`: only show your jobs

### `scontrol`
Gives detailed info about jobs.

**Example:**
```bash
scontrol show job <jobid>
```

### `sacct`
Shows accounting information (what ran, how long, how many resources used etc).

**Example:**
```bash
sacct -j <jobid> --format=JobID,JobName,Partition,AllocCPUs,State,ExitCode,Elapsed
```

### `scancel`
Cancels a job.

**Example:**
```bash
scancel <jobid>
```

---

## Typical Workflow
Here is a typical workflow for a job submission

1. Write a job script (`job.sh`)  
2. Check available ressources on the cluser `sinfo`
2. Submit it with `sbatch job.sh`  
3. Check status with `squeue -u <KU-ID>`  
4. If needed, get details with `scontrol show job <jobid>`  
5. After completion, check results with `sacct -j <jobid>`  
6. Cancel jobs (if necessary) with `scancel <jobid>`

---

## Quick Reference

| Command        | Purpose                                                  |
|----------------|----------------------------------------------------------|
| `sinfo`        | Shows the general state of partitions (queues) and nodes |
| `srun`         | Run interactively / test commands                        |
| `sbatch`       | Submit a job script                                      |
| `squeue`/`sjob`| List running and pending jobs                            |
| `scontrol`     | Show detailed job information                            |
| `sacct`        | Show accounting info (history, usage)                    |
| `scancel`      | Cancel a job                                             |

---

✅ With these commands completed you are setup for the exercises and can now run jobs on **Mjolnir**!



### Course directory structure

During the course we will use two main folders:

- **~/projects/course_3/data**: This folder is read-only and contains all the necessary data for the course, including the reference genomes, fastq data, and other files.
- **~/projects/course_3/people/<KU-ID>**: This folder is writable and would be the directory that you should use during the course as the contents are permanent across sessions.

### Conda environments

All the programs and packages that we will use during the course are installed in conda environments. You can activate the environments by running the following command in the terminal:

```bash
conda activate day1
```

To deactivate the environment, run:

```bash
conda deactivate
```
