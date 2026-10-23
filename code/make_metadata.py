import sys
import os


dir = sys.argv[1]
out_dir = sys.argv[2]

files = os.listdir(dir)
headers = []

for file in files:
  outfile = file.split(".")[-2] + "_metadata.tsv"
  outfile = os.path.join(out_dir, outfile)

  file = os.path.join(dir, file)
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


