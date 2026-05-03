from flask import Flask, render_template, request
from Bio.Seq import Seq
import seqtools

#################################################################
#
# This is my fantastic Bioinformatics Web Application
#
#################################################################

# My app
app = Flask(__name__)

@app.route("/")
def main():
    return render_template("index.html")

# Start the app (let's keep debug=True when building the )
@app.route("/motif_input.html")
def motif_input():
    return render_template("motif_input.html")


@app.route("/motif_results.html", methods=["POST"])
def motif_results():
    input_seq = seqtools.clean(request.form["input_seq"])
    motif_seq = seqtools.clean(request.form["motif_seq"])
    input_text = seqtools.chunks(input_seq, 120)
    motif_text = seqtools.chunks(motif_seq, 120)
    if motif_seq in input_seq:
        out_text = "The sequence DOES contain the motif"
    else:
        out_text = "The sequence does NOT contain the motif"
    return render_template("motif_results.html", **locals())

@app.route("/transform_input.html")
def transform_input():
    return render_template("transform_input.html")


@app.route("/transform_results.html", methods=["POST"])
def transform_results():
    input_seq = seqtools.clean(request.form["input_seq"])
    transform = request.form["transform"]
    input_seq = Seq(input_seq)
    if transform == "translate":
        output_seq = seqtools.cutseq(input_seq).translate()
    elif transform == "transcribe":
        output_seq = input_seq.transcribe()
    elif transform == "complement":
        output_seq = input_seq.complement()
    elif transform == "reverse_complement":
        output_seq = input_seq.reverse_complement()
    else:
        output_seq = "Unknow operation"

    output_text = seqtools.chunks(output_seq, 120)
    input_text = seqtools.chunks(input_seq, 120)
    return render_template("transform_results.html", **locals())

#New funtions that I added

#Compute the GC content

@app.route("/gc_input")
def gc_input():
    return render_template("gc_input.html")


@app.route("/gc_results", methods=["POST"])
def gc_results():
    seq = Seq(request.form["input_seq"])
    gc_content = 100 * (seq.count("G") + seq.count("C")) / len(seq)
    return render_template("gc_results.html", **locals())

#Compere two sequences

@app.route('/compare_two_seq_input')
def compare_input():
    return render_template('compare_two_seq_input.html')

@app.route('/compare_two_seq_result', methods=['POST'])
def compare_results():
    seq1 = request.form['seq1'].strip().upper()
    seq2 = request.form['seq2'].strip().upper()
    min_len = min(len(seq1), len(seq2))
    matches = sum(1 for a, b in zip(seq1[:min_len], seq2[:min_len]) if a == b)
    similarity = round((matches / min_len) * 100, 2) if min_len > 0 else 0
    
    return render_template('compare_two_seq_result.html', seq1=seq1, seq2=seq2, similarity=similarity)

#Score_seqs

def score_seqs(seq1, seq2, match, mismatch):
    """
    Computes an alignment score using match and mismatch values
    """
    if len(seq1) != len(seq2):
        return 0
    score = 0
    for i in range(len(seq1)):
        if seq1[i] == seq2[i]:
            score += match
        else:
            score += mismatch
    return score

@app.route('/score_seqs_input')
def score_input():
    return render_template('score_seqs_input.html')

@app.route('/score_seqs_results', methods=['POST'])
def score_results():
    seq1 = request.form['seq1'].strip().upper()
    seq2 = request.form['seq2'].strip().upper()
    match = int(request.form['match'])
    mismatch = int(request.form['mismatch'])
    
    score = score_seqs(seq1, seq2, match, mismatch)
    
    return render_template('score_seqs_result.html', seq1=seq1, seq2=seq2,
                           match=match, mismatch=mismatch, score=score)

app.run(debug=True)

