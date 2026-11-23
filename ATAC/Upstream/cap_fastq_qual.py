import argparse
import gzip

parser = argparse.ArgumentParser()
parser.add_argument("--input", required=True)
parser.add_argument("--output", required=True)
args = parser.parse_args()

def cap_qual(q):
    return ''.join(chr(min(ord(c), ord('J'))) for c in q.rstrip('\n'))

with open(args.input, "r") as fin, gzip.open(args.output, "wt") as fout:
    while True:
        h = fin.readline()
        if not h:
            break
        s = fin.readline()
        p = fin.readline()
        q = fin.readline()

        fout.write(h)
        fout.write(s)
        fout.write(p)
        fout.write(cap_qual(q) + "\n")
