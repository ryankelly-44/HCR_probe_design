###########################
## Probe Design Vignette ##
###########################
# The following is based on 
https://stackoverflow.com/questions/75940182/ncbi-blast-from-commandline-not-recognizing-the-blastn-command

###############################
## Forking the repo on github #
###############################
# First thing is to fork the directory into your own personal github. Prevents any issues with the tool updating and that causing issues with your own work.
# It should be avaialable in your github as a repo.
https://github.com/ryankelly-44/insitu_probe_generator

#################################
## Working in Jupyter Notebook ##
#################################

######################
## Create conda env ##
######################
## Follow https://hpc.nih.gov/docs/diy_installation/conda.html and then run the following:

source myconda;
export MAMBA_NO_BANNER=1;
mamba create -n probe_generator 

# Environment is now set but we need a relevant kernel for packages and stuff. 
pip install ipykernel
# Install the kernel on jupyter
python -m ipykernel install --user --name=hcr_probe_generator
# You should use this kernel for your analysis - keeps everything in check.

########################
## Set up jupyter env ##
########################
## This should all be done in a relevant directory:
# Should now be able to activate it and work using that environment
sinteractive  --mem=150g --gres=lscratch:250 -T --time=36:00:00
# Set tunnel and work from a tmux env
# Load jupyter
conda activate probe_generator
module load jupyter # python visualisation
 module load blast # required for alignment testing
jupyter notebook --ip localhost --port $PORT1 --no-browser

# Load jupyter and install the following:
!pip install biopython numpy pandas  # Should install those packages, if things are not working, check they're installed in terminal using conda list

# clone the github repo
!git clone https://github.com/ryankelly-44/insitu_probe_generator.git  (replace the html link to your own repo).
# This should move the repo into your working directory along with the relevant files. 

#########################
## Collecting sequence ##
#########################
# Will be using M35 GENCODE reference. Gene sequence collected via ensembl.
# https://useast.ensembl.org/info/website/tutorials/sequence.html [essentially, go to your gene and use the export data to collect the entire nucleotide sequence]
# Once the fasta is collected, run it through the following to convert it to a single line of nucleotides, no whitespace

# Example usage 
fasta_text = """>17 dna:chromosome chromosome:GRCm39:17:8653255:8661328:1
GGCTCCGCAGAGTGACCCTTTTTCTTGGAAAAGCGGTGGCGAGAGAAGTGAAGGTGGCTG
TTGGGTAGGGAGTCAAGACTCCTGGAAGGTGGAGAGGGTGGCGGGAGGATGAGCTCGCCG
GGCACAGAGAGCGCAGGGAAGAGCCTGCAGTACCGAGTGGACCACCTGCTCAGCGCCGTG
GAGAGCGAGCTGCAGGCGGGCAGCGAGAAGGGAGACCCCACCGAACGCGAACTGCGAGTG
GGCCTGGAGGAGAGCGAGCTGTGGCTGCGCTTCAAGGAGCTAACTAACGAGATGATTGTG
ACCAAGAACGGCAGGTAGGTGCGTGCTGCAAGCCGGCAGTCTGGGGCCTGGCGAGTGCCC
CTCGCCTCGGGGAGAGCATCTTTTCTTCCCAACCGGCCGACTTTGTTTCTTCCCGCTGAG
TTAACAGCTCCCCAGAGGATTCCTAAACCTTGGTTTCTCGGGAACTTTCCCCCTGACGAA
ACCTGAGGAGGAAGGAGGCATTCGAACTCTAGGGTTCCTAGGTGTATACTGGAATGACCA
GGTTTGCCTAGGGGGCCGAAACCCTTGGCTAGATTTGTCCCTCTGCTGTCCCGAGAACCC
GTGGGCTTAGTGGGGGGAGATGATTTGGTTCCTGAACTGAG"""

def extract_nucleotide_sequence(fasta_text):
    # Split the input text by new lines
    lines = fasta_text.split("\n")
    
    # Filter out lines that start with '>' and join the rest
    nucleotide_sequence = "".join([line for line in lines if not line.startswith(">")])
    
    # Remove any remaining spaces (if any)
    nucleotide_sequence = nucleotide_sequence.replace(" ", "")
    
    return nucleotide_sequence

cleaned_sequence = extract_nucleotide_sequence(fasta_text)
print(cleaned_sequence)
# You'll need the sequence for the script. 
# The output is what is requried for the tool. 

######################################
## Setting up the probe design tool ##
######################################
# Several changes should be made to accommodate 
# in the downloaded repo, make the following change:
in maker37cb;
    change 
    dt = [(np.unicode_,8),(np.unicode_,40),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.float),(np.float)]
    to
    dt = [(np.unicode_,8),(np.unicode_,40),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.float64),(np.float64)]   
# Its due to some issue with pandas.
# Save the final code script and you're ready to run

######################
## Running the tool ##
######################
# Open the UserInterface_v0.3.2 
# Enter parameters as suited.
# If running BLAST, make sure the module is loaded and the reference is here: /fdb/GENCODE/Gencode_mouse/release_M34/GRCm39.primary_assembly.genome.fa
# You should also be in the correct kernel.
# Genome 

# We want the fasta sequence for mouse - This needs to be the reference chromosome? - I've chosen GRCm39 and the Fasta from that
# We can simply redirect the script towards the reference information in Biowulf so it can work from there.
# /fdb/GENCODE/Gencode_mouse/release_M34/GRCm39.primary_assembly.genome.fa # NOTE THIS RELEASE IS SLIGHTLY OUT BUT IT"D BE FINE ALL THINGS CONSIDERED

# name = "T/Bra"
# fullseq = "cDNA" sequence - This means that we can only collect mRNA transcript 
# amplifier = "B1"
# pause = "40" this one i've no idea. How many bases from 5' end before hybridisation. 
# polyAT/polyCG = "7" Avoid low complexity sequences

# Testing 
# Using cDNA and collect that from ensembl
# Codescript tested using the Fgf8 mRNA (variant 5)
>NM_001379139.1 Mus musculus fibroblast growth factor 8 (Fgf8), transcript variant 5, mRNA
GAGCAGCCAGCGGCCACCGGCTCCAGCAGCGGCTCAGAGGGGTTCGGCGCGCGCGGCGAGCACGACATTC
CACGAGCCGCGTCGGGATAGCCGCTGGCCTCCCGCACCCCGACCTCCCTCAGCCTCCGCACCTTCGGCTT
GTCCCCCCGCGGCCTCCAGTGGGACGGCGTGACCCCGCTCGGGCTCTCAGTGCTCCCGGGGCCGCGCGCC
ATGGGCAGCCCCCGCTCCGCGCTGAGCTGCCTGCTGTTGCACTTGCTGGTTCTCTGCCTCCAAGCCCAGG
TAAGGAGCGCTGCGCAGAAGCGGGGGCCGGGCGCGGGGAACCCAGCTGACACTCTCGGGCAGGGACACGA
GGACCGACCCTTCGGCCAGCGCAGCAGGGCTGGAAAGAACTTTACAAATCCAGCCCCAAACTACCCCGAG
GAGGGATCTAAGGAACAGAGAGACAGTGTCCTGCCTAAAGTCACACAGCGAGAAGGCCCGGGCGGGGGGC
CTGCGCTGGGCAGGGAGCCCACTTCCCTGCTCCGAGCTGGCCGGGAGCCCCAGGGTGTTTCCCAACAGCA
TGTGAGGGAGCAGAGCCTGGTGACGGATCAGCTCAGCCGCCGCCTCATCCGGACCTACCAGCTCTACAGC
CGCACCAGCGGGAAGCACGTGCAGGTCCTGGCCAACAAGCGCATCAACGCCATGGCAGAAGACGGAGACC
CCTTCGCGAAGCTCATTGTGGAGACCGATACTTTTGGAAGCAGAGTCCGAGTTCGCGGCGCAGAGACAGG
TCTCTACATCTGCATGAACAAGAAGGGGAAGCTAATTGCCAAGAGCAACGGCAAAGGCAAGGACTGCGTA
TTCACAGAGATCGTGCTGGAGAACAACTACACGGCGCTGCAGAACGCCAAGTACGAGGGCTGGTACATGG
CCTTTACCCGCAAGGGCCGGCCCCGCAAGGGCTCCAAGACGCGCCAGCATCAGCGCGAGGTGCACTTCAT
GAAGCGCCTGCCGCGGGGCCACCACACCACCGAGCAGAGCCTGCGCTTCGAGTTCCTCAACTACCCGCCC
TTCACGCGCAGCCTGCGCGGCAGCCAGAGGACTTGGGCCCCGGAGCCCCGATAGGCGCTCGCCCAGCTCC
TCCCCACCCAGCCGGCCGAGGAATCCAGCGGGAGCTCGGCGGCACAGCAAAGGGGAGGGGCTGGGGAGCT
GCCTTCTAGTTGTGCATATTGTTTGCTGTTGGGTTTTTTTGTTTTTTGTTTTTTGTTTTTGTTTTTTGTT
TTTTAAACAAAAGAGAGGCTCTATTTTTGTATTCCACTGGCTGTGGTGTCTGTCTTCTTAGCTCTCAGGA
AAAGCCCACTAGTGACCTAAGACTGGGTTCCTCTGGGGTTCCCTGGGGTGGAGGGCTCTCTGGTCTGTTC
TCCTGAAATCCCAGGATTGGCAGGGTACCTGGCCAGGCCAACCAGGGCCACTCTGTACCCCCGGCAGGGG
GAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGATATTAGGCCTAGGTCAGTCCTTTAGGGGAGTG
GGTGTCAGTGAAGGTGGCTGTGTACCAGTTACTATTAAATGACTGAATTTAACTTGCATATTA



###############################
# Improvements to the script ##
###############################

# Remove additional low complexity sequences: Adjust script to remove highly repetitive sequence.
# Make sure the DNA is the correct format (T not U)
# The outputs are kinda all over the place and it'd nice to organise everything so that for each run, we collect the outputs and inputs where appropriate. 
# I cant get the seqs output to be saved for some reason. It appears to be related to the number of 

# Broad notes:
# packages should be installed via conda. Dunno why but that's how i resolved a bunch of my problems. Probably something messy in my environment.
# Best tested first using probe targets known to work (like Tbxt) before later testing against alternative targets. 




########
##
#######
