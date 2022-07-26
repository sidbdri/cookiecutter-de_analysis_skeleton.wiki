- can't find fastq files

check all the fastq.gz files are in the sample folder. For older data, the fastq.gz files are compressed with genozip. To re-run an older project, the init script will NOT check .genozip, thus will result in an error when inputting those files into the mapper.