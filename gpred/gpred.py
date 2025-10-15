import argparse
import sys
import os
import csv
import re
import textwrap
from re import Pattern
from pathlib import Path
from typing import List, Union, Optional


def isfile(path: str) -> Path:  # pragma: no cover
    """Check if path is an existing file.

    :param path: (str) Path to the file

    :raises ArgumentTypeError: If file does not exist

    :return: (Path) Path object of the input file
    """
    myfile = Path(path)
    if not myfile.is_file():
        if myfile.is_dir():
            msg = f"{myfile.name} is a directory."
        else:
            msg = f"{myfile.name} does not exist."
        raise argparse.ArgumentTypeError(msg)
    return myfile


def get_arguments(): # pragma: no cover
    """Retrieves the arguments of the program.
    :return: An object that contains the arguments
    """
    # Parsing arguments
    parser = argparse.ArgumentParser(description=__doc__, usage=
                                     "{0} -h"
                                     .format(sys.argv[0]))
    parser.add_argument('-i', dest='genome_file', type=isfile, required=True, 
                        help="Complete genome file in fasta format")
    parser.add_argument('-g', dest='min_gene_len', type=int, 
                        default=50, help="Minimum gene length to consider (default 50).")
    parser.add_argument('-s', dest='max_shine_dalgarno_distance', type=int, 
                        default=16, help="Maximum distance from start codon "
                        "where to look for a Shine-Dalgarno motif (default 16).")
    parser.add_argument('-d', dest='min_gap', type=int, default=40,
                        help="Minimum gap between two genes - shine box not included (default 40).")
    parser.add_argument('-p', dest='predicted_genes_file', type=Path, 
                        default=Path("predict_genes.csv"),
                        help="Tabular file giving position of predicted genes")
    parser.add_argument('-o', dest='fasta_file', type=Path,
                        default=Path("genes.fna"),
                        help="Fasta file giving sequence of predicted genes")
    return parser.parse_args()

#Question 1 : 
def read_fasta(fasta_file: Path) -> str:
    """Extract genome sequence from fasta files.

    :param fasta_file: (Path) Path to the fasta file.
    :return: (str) Sequence from the genome. 
    """
    sequence = []
    with open(fasta_file, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(">"):
                continue
            sequence.append(line)
    return "".join(sequence).upper()
    pass    

#Question 2 : 
def find_start(start_regex: Pattern, sequence: str, start: int, stop: int) -> Union[int, None]:
    """Find next start codon before a end position.

    :param start_regexp: A regex object that identifies a start codon.
    :param sequence: (str) Sequence from the genome
    :param start: (int) Start position of the research
    :param stop: (int) Stop position of the research
    :return: (int) If exist, position of the start codon. Otherwise None. 
    """
    m = start_regex.search(sequence, start, stop)
    return m.start(0) if m else None
    pass    

#Question 2 :
def find_stop(stop_regex: Pattern, sequence: str, start: int) -> Union[int, None]:
    """Find next stop codon that should be in the same reading phase as the start.

    :param stop_regexp: A regex object that identifies a stop codon.
    :param sequence: (str) Sequence from the genome
    :param start: (int) Start position of the research
    :return: (int) If exist, position of the stop codon. Otherwise None. 
    """
    for m in stop_regex.finditer(sequence, start):
        pos = m.start(0)
        if (pos - start) % 3 == 0:
            return pos
    return None
    pass    

#Question 2 : 
def has_shine_dalgarno(shine_regex: Pattern, sequence: str, start: int, max_shine_dalgarno_distance: int) -> bool:
    """Find a shine dalgarno motif before the start codon

    :param shine_regexp: A regex object that identifies a shine-dalgarno motif.
    :param sequence: (str) Sequence from the genome
    :param start: (int) Position of the start in the genome
    :param max_shine_dalgarno_distance: (int) Maximum distance of the shine dalgarno to the start position
    :return: (boolean) true -> has a shine dalgarno upstream to the gene, false -> no
    """
    window_start = start - max_shine_dalgarno_distance
    window_end = start - 6  # -6 nt en amont du codon start

    if window_start < 0:
        return False
    if window_end <= window_start:
        return False  # fenêtre vide
    return shine_regex.search(sequence, window_start, window_end) is not None
    pass

#Question 3 
def predict_genes(sequence: str, start_regex: Pattern, stop_regex: Pattern, shine_regex: Pattern, 
                  min_gene_len: int, max_shine_dalgarno_distance: int, min_gap: int) -> List:
    """Predict most probable genes

    :param sequence: (str) Sequence from the genome.
    :param start_regexp: A regex object that identifies a start codon.
    :param stop_regexp: A regex object that identifies a stop codon.
    :param shine_regexp: A regex object that identifies a shine-dalgarno motif.
    :param min_gene_len: (int) Minimum gene length.
    :param max_shine_dalgarno_distance: (int) Maximum distance of the shine dalgarno to the start position.
    :param min_gap: (int) Minimum distance between two genes.
    :return: (list) List of [start, stop] position of each predicted genes.
    """
    genes: List[List[int]] = []
    n = len(sequence)
    pos = 0  

    while n - pos >= min_gap:
        s = find_start(start_regex, sequence, pos, n)
        if s is None:
            
            break

        t = find_stop(stop_regex, sequence, s)  # cherche en aval dans le même cadre
        if t is not None:
            gene_len = (t - s) + 3  # longueur en nt, stop inclus
            if gene_len >= min_gene_len and has_shine_dalgarno(
                shine_regex, sequence, s, max_shine_dalgarno_distance
            ):
                
                genes.append([s + 1, t + 3])
               
                pos = t + 3 + min_gap
            else:
                pos = s + 1
        else:
            pos = s + 1

    return genes
    pass


def write_genes_pos(predicted_genes_file: Path, probable_genes: List[List[int]]) -> None:
    """Write list of gene positions.

    :param predicted_genes_file: (Path) Output file of gene positions.
    :param probable_genes: List of [start, stop] position of each predicted genes.
    """
    try:
        with predicted_genes_file.open("wt") as predict_genes:
            predict_genes_writer = csv.writer(predict_genes, delimiter=",")
            predict_genes_writer.writerow(["Start", "Stop"])
            predict_genes_writer.writerows(probable_genes)
    except IOError:
        sys.exit("Error cannot open {}".format(predicted_genes_file))


def write_genes(fasta_file: Path, sequence: str, probable_genes: List[List[int]], sequence_rc: str, 
                probable_genes_comp: List[List[int]]):
    """Write gene sequence in fasta format

    :param fasta_file: (Path) Output fasta file.
    :param sequence: (str) Sequence of genome file in 5'->3'.
    :param probable_genes: (list) List of [start, stop] position of each predicted genes in 5'->3'.
    :param sequence_rc: (str) Sequence of genome file in 3' -> 5'.
    :param probable_genes_comp: (list)List of [start, stop] position of each predicted genes in 3' -> 5'.
    """
    try:
        with open(fasta_file, "wt") as fasta:
            for i,gene_pos in enumerate(probable_genes):
                fasta.write(">gene_{0}{1}{2}{1}".format(
                    i+1, os.linesep, 
                    textwrap.fill(sequence[gene_pos[0]-1:gene_pos[1]])))
            i = i+1
            for j,gene_pos in enumerate(probable_genes_comp):
                fasta.write(">gene_{0}{1}{2}{1}".format(
                            i+1+j, os.linesep,
                            textwrap.fill(sequence_rc[gene_pos[0]-1:gene_pos[1]])))
    except IOError:
        sys.exit("Error cannot open {}".format(fasta_file))


def reverse_complement(sequence: str) -> str:
    """Get the reverse complement

    :param sequence: (str) DNA Sequence.
    :return: (str) Reverse complemented sequence.
    """
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
    return ''.join([complement[base] for base in sequence[::-1]])


#==============================================================
# Main program
#==============================================================
def main() -> None: # pragma: no cover
    """
    Main program function
    """
    args = get_arguments()

    start_regex = re.compile(r'AT[TG]|[ATCG]TG')
    stop_regex  = re.compile(r'TA[GA]|TGA')
    shine_regex = re.compile(r'A?G?GAGG|GGAG|GG.{1}GG')

    # ENTREE = -i (ne pas confondre avec -o)
    sequence = read_fasta(args.genome_file)
    genome_len = len(sequence)

    # brin +
    probable_genes_plus = predict_genes(
        sequence, start_regex, stop_regex, shine_regex,
        args.min_gene_len, args.max_shine_dalgarno_distance, args.min_gap
    )

    # brin -  (reverse-complement)
    sequence_rc = reverse_complement(sequence)
    probable_genes_minus_rc = predict_genes(
        sequence_rc, start_regex, stop_regex, shine_regex,
        args.min_gene_len, args.max_shine_dalgarno_distance, args.min_gap
    )

    # conversion des positions RC -> forward 1-based
    probable_genes_minus_forward = [
        [genome_len - stop + 1, genome_len - start + 1]
        for (start, stop) in probable_genes_minus_rc
    ]

    # sorties
    args.predicted_genes_file.parent.mkdir(parents=True, exist_ok=True)
    args.fasta_file.parent.mkdir(parents=True, exist_ok=True)

    probable_genes_all = sorted(
        probable_genes_plus + probable_genes_minus_forward,
        key=lambda x: (x[0], x[1])
    )
    write_genes_pos(args.predicted_genes_file, probable_genes_all)
    write_genes(args.fasta_file, sequence, probable_genes_plus, sequence_rc, probable_genes_minus_rc)

    print(f"[OK] + : {len(probable_genes_plus)}  - : {len(probable_genes_minus_rc)}")
    print(f"[OK] CSV : {args.predicted_genes_file}")
    print(f"[OK] FASTA : {args.fasta_file}")


if __name__ == '__main__':
    main()
