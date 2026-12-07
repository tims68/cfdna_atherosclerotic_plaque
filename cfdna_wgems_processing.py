import subprocess
import json
import argparse
import csv
from csv import DictReader
import os

argParser = argparse.ArgumentParser()
argParser.add_argument("-j", "--json", help="Path to your JSON file to read in the parameters")

args = argParser.parse_args()

# Opening JSON file
f = open(args.json)

# returns JSON object as
# a dictionary
data = json.load(f)

# Closing file
f.close()

# defining variables
working_dir = data['working_directory']
s_file = data['sample_file']
data_dir = data['data_directory']
sam_dir = data['samtools_directory']
samblaster_dir = data['samblaster_directory']
temp_dir = "{}temp_cfdna_pipe".format(working_dir)
out_dir = "{}out_cfdna_pipe".format(working_dir)
err_dir = "{}err_cfdna_pipe".format(working_dir)
gen_dir = "{}genome".format(working_dir)
mbias_dirty_dir = "{}mbias_dirty/".format(data_dir)
mbias_clean_dir = "{}mbias_clean/".format(data_dir)
if not os.path.exists(out_dir):
    os.makedirs(out_dir)
if not os.path.exists(err_dir):
    os.makedirs(err_dir)
if not os.path.exists(temp_dir):
    os.makedirs(temp_dir)
if not os.path.exists(mbias_dirty_dir):
    os.makedirs(mbias_dirty_dir)
if not os.path.exists(mbias_clean_dir):
    os.makedirs(mbias_clean_dir)
if not os.path.exists(gen_dir):
    print("Genome folder \"genome\" missing in working directory: {}".format(working_dir))
    sys.exit()

# Reading in sample sheet
def read_data(dir,file):
    with open("{}{}".format(dir,file), 'r') as csv_file:
        reader = csv.reader(csv_file, delimiter='\t')
        d = list(reader)
    return(d)

def sbatch(job_name, command, out_dir, err_dir, time=4, mem=2, tasks=20, dep=''):
    # Check dependency
    if dep != '':
        dep = '--dependency=afterok:{} --kill-on-invalid-dep=yes '.format(dep)

    sbatch_command = "sbatch -J {} -o {}/{}.out -e {}/{}.err --mail-user=$USER --mail-type=FAIL -t {}:00:00 --mem={}G --ntasks-per-node={} --wrap='{}' {}".format(job_name, out_dir, job_name, err_dir, job_name, time, mem, tasks, command, dep)
    sbatch_response = subprocess.getoutput(sbatch_command)
    job_id = sbatch_response.split(' ')[-1].strip()
    # Uncomment the two line below to troubleshoot sbatch errors
    # print(sbatch_response)
    # print(sbatch_command)
    return job_id

# Reading in sample sheet
def read_data_dic(dir,file):
    with open("{}{}".format(dir,file), 'r') as csv_file:
        dict_reader = DictReader(csv_file, delimiter = "\t")
        list_of_dict = list(dict_reader)
    return(list_of_dict)

# Building a merged file for each sample
def merge(job_name, list_files, out_file, out_dir, err_dir, time=1):
    # Build the command for fastqc
     command = "cat {} > {}".format(list_files,out_file)
     # Pass job name and command to sbatch
     # sbatch() will return the job_id
     job_id = sbatch(job_name, command, out_dir, err_dir)
    # Return the job id
     return job_id

def fastqc(job_name, file_name, out_dir, err_dir, dep_name=''):
    # Build the command for fastqc
     command = "fastqc {}".format(file_name)
     # Pass job name and command to sbatch
     # sbatch() will return the job_id
     if dep_name != '':
         job_id = sbatch(job_name, command, out_dir, err_dir, dep = dep_name)
     else:
         job_id = sbatch(job_name, command, out_dir, err_dir)
    # Return the job id
     return job_id

def trim(job_name, file_name_f, file_name_r, out_dir, err_dir, dep_name=''):
     # Build the command for fastqc
      command = "trim_galore --output_dir {} --phred33 --gzip --paired {} {}".format(data_dir, file_name_f, file_name_r)
      # print("Trimming command sample {}: {}".format(job_name,command))
      # Pass job name and command to sbatch
      # sbatch() will return the job_id
      if dep_name != '':
          job_id = sbatch(job_name, command, out_dir, err_dir, time=25, mem=8, dep = dep_name)
      else:
          job_id = sbatch(job_name, command, out_dir, err_dir, time=25, mem=8)
     # Return the job id
      return job_id

def bismark(job_name, file_name_f, file_name_r, out_dir, err_dir, temp_dir, dep_name=''):
     # Build the command for fastqc
      command = "bismark -N 0 -L 20  --genome_folder {} --output_dir  {} --bowtie2 --samtools_path {} --temp_dir {} --multicore 10 -1 {} -2 {}".format(gen_dir, data_dir, sam_dir, temp_dir, file_name_f, file_name_r)
      # print("Bismark command sample {}: {}".format(job_name,command))
      # Pass job name and command to sbatch
      # sbatch() will return the job_id
      if dep_name != '':
          job_id = sbatch(job_name, command, out_dir, err_dir, time=90, mem=300, dep = dep_name)
      else:
          job_id = sbatch(job_name, command, out_dir, err_dir, time=90, mem=300)
     # Return the job id
      return job_id

def sort_dedup(job_name, file_name, out_dir, err_dir, dep_name=''):
    out_file_name = "{}{}".format(file_name[:-7],".sorted.dedup.bam")
    # Build the command for fastqc
    command = "{}samtools  view -h {} |  {}samblaster -r | {}samtools sort -o {} -@ 6 -m 8M -l 9".format(sam_dir, file_name, samblaster_dir, sam_dir, out_file_name)
    # print("Sort deduplication command sample {}: {}".format(job_name,command))
    # Pass job name and command to sbatch
    # sbatch() will return the job_id
    if dep_name != '':
        job_id = sbatch(job_name, command, out_dir, err_dir, time=30, mem=30, dep = dep_name)
    else:
        job_id = sbatch(job_name, command, out_dir, err_dir, time=30, mem=30)
    # Return the job id
    return job_id

def resort(job_name, file_name, out_dir, err_dir, dep_name=''):
    out_file_name = "{}{}".format(file_name[:-4],"_readname.bam")
    # Build the command for fastqc
    command = "{}samtools sort -n {} -o {}".format(sam_dir, file_name, out_file_name)
    # print("Resort command sample {}: {}".format(job_name,command))
    # Pass job name and command to sbatch
    # sbatch() will return the job_id
    if dep_name != '':
        job_id = sbatch(job_name, command, out_dir, err_dir, time=30, mem=8, dep = dep_name)
    else:
        job_id = sbatch(job_name, command, out_dir, err_dir, time=30, mem=8)
    # Return the job id
    return job_id

def bismark_meth(job_name, file_name, out_dir, err_dir, dep_name=''):
    # Build the command for fastqc
    command = "bismark_methylation_extractor --genome_folder {} -p --samtools_path {} --output_dir {} --gzip --bedGraph --cytosine_report --comprehensive --merge_non_CpG --ignore 4 --ignore_r2 15 --ignore_3prime_r2 3 --multicore 20 {}".format(gen_dir, sam_dir, data_dir, file_name)
    # print("Bismak methylation command sample {}: {}".format(job_name,command))
    # Pass job name and command to sbatch
    # sbatch() will return the job_id
    if dep_name != '':
        job_id = sbatch(job_name, command, out_dir, err_dir, time=30, mem=8, dep = dep_name)
    else:
        job_id = sbatch(job_name, command, out_dir, err_dir, time=30, mem=8)
    # Return the job id
    return job_id

def rm_context(job_name, file_name_non, file_name_cpg, out_dir, err_dir, dep_name=''):
    # Build the command for fastqc
    command = "rm {} {}".format(file_name_non, file_name_cpg)
    # print("Bismak methylation command sample {}: {}".format(job_name,command))
    # Pass job name and command to sbatch
    # sbatch() will return the job_id
    if dep_name != '':
        job_id = sbatch(job_name, command, out_dir, err_dir, time=1, mem=4, dep = dep_name)
    else:
        job_id = sbatch(job_name, command, out_dir, err_dir, time=1, mem=4)
    # Return the job id
    return job_id

def mbias(job_name, file_name, out_dir, err_dir, dep_name=''):
    # Build the command for fastqc
    command = "bismark_methylation_extractor --samtools_path {} --output_dir {} --multicore 20 --mbias_only {}".format(sam_dir, mbias_dirty_dir, file_name)
    # print("Mbias command sample {}: {}".format(job_name,command))
    # Pass job name and command to sbatch
    # sbatch() will return the job_id
    if dep_name != '':
        job_id = sbatch(job_name, command, out_dir, err_dir, time=6, mem=4, dep = dep_name)
    else:
        job_id = sbatch(job_name, command, out_dir, err_dir, time=6, mem=4)
    # Return the job id
    return job_id

samples_sheet_d = read_data_dic(working_dir,s_file)

for sample in samples_sheet_d:
    print("Processing sample: {}".format(sample['sample']))
    merge_f = ''
    merge_r = ''
    # Creating command for launching merging for forward and reverse files
    x = range(1,(int(sample['n_fq'])+1))
    for n in x:
        # print(n)
        merge_f += "{}{} ".format(data_dir,sample["fq_{}_F".format(n)])
        merge_r += "{}{} ".format(data_dir,sample["fq_{}_R".format(n)])
    # print(merge_f)
    # print(merge_r)
    print("Merging fastq files...")
    # Creating path to merged file for forward and reverse files
    loc_f_file = "{}{}{}".format(data_dir,sample['sample'],"_m_1.fq.gz")
    loc_r_file = "{}{}{}".format(data_dir,sample['sample'],"_m_2.fq.gz")
    # Booleans for whether dependency is needed for QC or it can be thrown straight through
    no_dep_f_merge = False
    no_dep_r_merge = False
    no_dep_trim = False
    no_dep_bis = False
    no_dep_sort = False
    no_dep_resort = False

    # Checking presence of merged forward file
    if os.path.isfile(loc_f_file):
        no_dep_f_merge = True
        print("Forward merged file for sample {} exists: {}, therefore skipping merging step".format(sample['sample'],loc_f_file))
    else:
        print("Launch merging forward")
        id_merge_f = merge("merge_forward_{}".format(sample['sample']),merge_f,loc_f_file, out_dir, err_dir)
        # print("ID of merge forward: {}".format(id_merge_f))
    # Checking presence of merged reverse file
    if os.path.isfile(loc_r_file):
        no_dep_r_merge = True
        print("Reverse merged file for sample {} exists: {}, therefore skipping merging step".format(sample['sample'],loc_r_file))
    else:
        print("Launch merging reverse")
        id_merge_r = merge("merge_reverse_{}".format(sample['sample']),merge_r,loc_r_file, out_dir, err_dir)
        # print("ID of merge reverse: {}".format(id_merge_r))
    # Creating path to fastq files
    loc_f_fqc_file = "{}{}".format(loc_f_file[:-6],"_fastqc.html")
    loc_r_fqc_file = "{}{}".format(loc_r_file[:-6],"_fastqc.html")
    # print("FastQC files: {}".format(loc_f_fqc_file))
    print("FASTQC raw files...")
    # Checking if dependency is needed for launching QC based on pre-merged files
    if os.path.isfile(loc_f_fqc_file) & os.path.isfile(loc_r_fqc_file):
        print("Fastqc files exist for sample {}, therefore skipping fastqc step".format(sample['sample']))
    else:
        # print("Didn't find fastq files")
        if no_dep_f_merge == True & no_dep_r_merge == True:
            # Launch qc without dependency
            # print("No QC dependency needed")
            id_fqc_f = fastqc("fastqc_forward_{}".format(sample['sample']),loc_f_file, out_dir, err_dir)
            id_fqc_r = fastqc("fastqc_reverse_{}".format(sample['sample']),loc_r_file, out_dir, err_dir)
        else:
            # Launch qc with dependency
            # print("QC dependency needed")
            id_fqc_f = fastqc("fastqc_forward_{}".format(sample['sample']),loc_f_file, out_dir, err_dir,dep_name=id_merge_f)
            id_fqc_r = fastqc("fastqc_reverse_{}".format(sample['sample']),loc_r_file, out_dir, err_dir,dep_name=id_merge_r)
    loc_f_tri_file = "{}{}".format(loc_f_file[:-6],"_val_1.fq.gz")
    loc_r_tri_file = "{}{}".format(loc_r_file[:-6],"_val_2.fq.gz")
    # print("Trimmed files: {}".format(loc_f_fqc_file))
    print("Trimming raw files...")
    # Checking if dependency is needed for launching QC based on pre-merged files
    if os.path.isfile(loc_f_tri_file) & os.path.isfile(loc_r_tri_file):
        print("Trim fastq files exist for sample {}, therefore skipping trimming step.".format(sample['sample']))
        no_dep_trim = True
    else:
        # print("Didn't find trimmed fastq files")
        # Checking if dependency is needed for launching cutadapt based on pre-merged files
        if no_dep_f_merge == True & no_dep_r_merge == True:
            # Launch cutadapt without dependency
            # print("No trim dependency needed")
            id_trim = trim("trim_{}".format(sample['sample']),loc_f_file, loc_r_file, out_dir, err_dir)
        else:
            # print("Trim dependency needed")
            id_trim = trim("trim_{}".format(sample['sample']),loc_f_file, loc_r_file, out_dir, err_dir,dep_name="{},{}".format(id_merge_f,id_merge_r))
            # Launch cutadapt with dependency
    # Creating path to fastq trimmed files
    loc_f_fqc_tri_file = "{}{}".format(loc_f_tri_file[:-6],"_fastqc.html")
    loc_r_fqc_tri_file = "{}{}".format(loc_f_tri_file[:-6],"_fastqc.html")
    # print("Trimmed fastQC files: {}".format(loc_f_fqc_tri_file))
    print("FastQC trimmed files...")
    # Checking if dependency is needed for launching QC based on pre-merged files
    if os.path.isfile(loc_f_fqc_tri_file) & os.path.isfile(loc_f_fqc_tri_file):
        print("Trimmed fastQC files exist for sample {}, therefore skipping trimmed fastQC step.".format(sample['sample']))
    else:
        # print("Didn't fastQC file for trimmed data.")
        if no_dep_trim == True:
            # Launch qc without dependency
            # print("No Trim dependency needed")
            id_fqc_tri_f = fastqc("fastqc_trim_forward_{}".format(sample['sample']),loc_f_tri_file, out_dir, err_dir)
            id_fqc_tri_r = fastqc("fastqc_trim_reverse_{}".format(sample['sample']),loc_r_tri_file, out_dir, err_dir)
        else:
            # Launch qc with dependency
            # print("Trim dependency needed")
            id_fqc_tri_f = fastqc("fastqc_trim_forward_{}".format(sample['sample']),loc_f_tri_file, out_dir, err_dir,dep_name=id_trim)
            id_fqc_tri_r = fastqc("fastqc_trim_reverse_{}".format(sample['sample']),loc_r_tri_file, out_dir, err_dir,dep_name=id_trim)
    print("Bismark mapping...")
    # Creating path to bismark output files
    loc_bism_file = "{}{}".format(loc_f_tri_file[:-6],"_bismark_bt2_pe.bam")
    # print("Bismark files: {}".format(loc_bism_file))
    # Checking if dependency is needed for launching QC based on pre-merged files
    if os.path.isfile(loc_bism_file):
        print("Bismark file exists for sample {}, therefore skipping bismark step".format(sample['sample']))
        no_dep_bis = True
    else:
        # print("Didn't find bimark fastq files")
        if no_dep_trim == True:
            # Launch qc without dependency
            # print("No Trim dependency needed")
            id_bismark = bismark("bismark_{}".format(sample['sample']),loc_f_tri_file, loc_r_tri_file, out_dir, err_dir, temp_dir)
        else:
            # Launch qc with dependency
            # print("Trim dependency needed")
            id_bismark = bismark("bismark_{}".format(sample['sample']),loc_f_tri_file, loc_r_tri_file, out_dir, err_dir, temp_dir, dep_name=id_trim)
    print("Deduplication and sorting...")
    # Deduplication
    loc_dedup_file = "{}{}".format(loc_bism_file[:-7],".sorted.dedup.bam")
    # print("Dedup file: {}".format(loc_dedup_file))
    # Checking if dependency is needed for launching QC based on pre-merged files
    if os.path.isfile(loc_dedup_file):
        print("Dedup file exists for sample {}, therefore skipping deduplication step".format(sample['sample']))
        no_dep_sort = True
    else:
        # print("Didn't find bimark fastq files")
        if no_dep_bis == True:
            # Launch qc without dependency
            # print("No Bismark dependency needed")
            id_sort_dedup = sort_dedup("sort_dedup_{}".format(sample['sample']),loc_bism_file, out_dir, err_dir)
        else:
            # Launch qc with dependency
            # print("Bismark dependency needed")
            id_sort_dedup = sort_dedup("sort_dedup_{}".format(sample['sample']),loc_bism_file, out_dir, err_dir, dep_name=id_bismark)
    print("Re-sorting...")
    # Sorting for methylation calls
    loc_resort_file = "{}{}".format(loc_dedup_file[:-4],"_readname.bam")
    # print("Dedup file: {}".format(loc_resort_file))
    # Checking if dependency is needed for launching QC based on pre-merged files
    if os.path.isfile(loc_resort_file):
        print("Re-sorted file exists for sample {}, therefore skipping re-sorting step".format(sample['sample']))
        no_dep_resort = True
    else:
        # print("Didn't find bimark fastq files")
        if no_dep_sort == True:
            # Launch qc without dependency
            # print("No sort deduplication dependency needed")
            id_resort = resort("resort_{}".format(sample['sample']),loc_dedup_file, out_dir, err_dir)
        else:
            # Launch qc with dependency
            # print("Sort deduplication dependency needed")
            id_resort = resort("resort_{}".format(sample['sample']),loc_dedup_file, out_dir, err_dir, dep_name=id_sort_dedup)
    print("Mbias plotting...")
    # Mboas plotting
    loc_mbias_file = "{}{}".format(loc_resort_file[:-4],".M-bias.txt")
    # print("Mbias file: {}".format(loc_mbias_file)
    # Checking if dependency is needed for launching QC based on pre-merged files
    if os.path.isfile(loc_mbias_file):
        print("Bismark Mbias plot exists for sample {}, therefore skipping Mbias plot step".format(sample['sample']))
    else:
        print("Didn't find Mbias plot files")
        if no_dep_resort == True:
            # Launch qc without dependency
            print("No resort dependency needed")
            id_mbias = mbias("mbias_{}".format(sample['sample']),loc_resort_file, out_dir, err_dir)
        else:
            # Launch qc with dependency
            print("Resort dependency needed")
            id_mbias = mbias("mbias_{}".format(sample['sample']),loc_resort_file, out_dir, err_dir, dep_name=id_resort)
    print("Bismark extraction...")
    # Methylation calls with Bismark
    loc_bis_meth_file = "{}{}".format(loc_resort_file[:-4],".bismark.cov.gz")
    loc_non_cpg_file = "{}{}".format(loc_resort_file[:-4],".txt.gz")
    loc_cpg_file = "{}{}".format(loc_resort_file[:-4],".txt.gz")
    # Creating location of Non_CpG_context file
    delimiter = '/'
    # Split the string using the delimiter
    elements_noncpg = loc_non_cpg_file.split(delimiter)
    # Add something to the last element
    last_el_noncpg = elements_noncpg[-1]
    mod_last_el_noncpg = "Non_CpG_context_{}".format(last_el_noncpg)
    # Update the last element in the list
    elements_noncpg[-1] = mod_last_el_noncpg
    # Collate the elements into a new string using the delimiter
    loc_non_cpg_file_m = delimiter.join(elements_noncpg)
    # Creating location of CpG_context file
    elements_cpg = loc_cpg_file.split(delimiter)
    # Add something to the last element
    last_el_cpg = elements_cpg[-1]
    mod_last_el_cpg = "CpG_context_{}".format(last_el_cpg)
    # Update the last element in the list
    elements_cpg[-1] = mod_last_el_cpg
    # Collate the elements into a new string using the delimiter
    loc_cpg_file_m = delimiter.join(elements_cpg)
    # Checking if dependency is needed for launching QC based on pre-merged files
    if os.path.isfile(loc_bis_meth_file):
        print("Bismark methylation file exists for sample {}, therefore skipping re-sorting step".format(sample['sample']))
    else:
        # print("Didn't find bismark methylation files")
        if no_dep_resort == True:
            # Launch qc without dependency
            # print("No resort dependency needed")
            id_bis_meth = bismark_meth("bismark_meth_{}".format(sample['sample']), loc_resort_file, out_dir, err_dir)
            id_rm_context = rm_context("rm_context_{}".format(sample['sample']), loc_non_cpg_file_m, loc_cpg_file_m, out_dir, err_dir, dep_name=id_bis_meth)
        else:
            # Launch qc with dependency
            # print("REsort dependency needed")
            id_bis_meth = bismark_meth("bismark_meth_{}".format(sample['sample']), loc_resort_file, out_dir, err_dir, dep_name=id_resort)
            id_rm_context = rm_context("rm_context_{}".format(sample['sample']), loc_non_cpg_file_m, loc_cpg_file_m, out_dir, err_dir, dep_name=id_bis_meth)
    # sbatch("my_simple_job", "echo Hello World", out_dir, err_dir) # call the sbatch function, but provide job_name and command parameters.
