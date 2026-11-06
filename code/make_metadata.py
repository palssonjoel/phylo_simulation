import sys
import os

dir = sys.argv[1]
#out_dir = sys.argv[2]

for subdir in os.listdir(dir):

    # Subdirs are just numbers as strings, use this to check for corrects dirs
    if not subdir.isdigit():
        continue

    file_path = os.path.join(dir, subdir, "sample_seqs")

    print(f"Processing: {file_path}", flush=True)

    if not os.path.isdir(file_path):
        print(f"Directory does not exist: {file_path}")
        continue

    files = os.listdir(file_path)

    for file in files:
      
          outfile = file.split(".")[-2] + "_metadata.tsv"
          outfile = os.path.join(file_path, outfile)
      
          file = os.path.join(file_path, file)
          with open(file, "r") as file, open(outfile, "w") as outfile:
            outfile.write("name\tlocation\tdate\n")
            for line in file:
              if line.startswith(">"):
                line = line.replace(">", "")
                line = line.rstrip()
      
                split_line = line.split("|")
                limit = len(split_line)
                n = 0
      
                for i in split_line:
                  if n == 0:
                    outfile.write(f"{line}\t")         
                  elif n < limit-1:
                    outfile.write(f"{i}\t")
                  else: 
                    i = i.strip()
                    outfile.write(f"{i}\n")
                  n += 1
