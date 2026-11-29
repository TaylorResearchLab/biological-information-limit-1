"""Render BICS Figure 7 using the equal-prior TCR reference calculation."""
import argparse
from math import log2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def entropy(p):
    return -p*log2(p)-(1-p)*log2(1-p)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    args = p.parse_args()
    n = range(1, 9)
    a = [(10/11)**i for i in n]
    b = [(1/11)**i for i in n]
    mi = [entropy((x+y)/2)-(entropy(x)+entropy(y))/2 for x,y in zip(a,b)]
    assert [round(mi[i],3) for i in (0,1,2,3,7)] == [.561,.613,.546,.475,.285]
    assert mi.index(max(mi)) == 1
    fig, ax = plt.subplots(figsize=(8, 5.06))
    a1, = ax.plot(n, mi, '-o', color='#1769a2', lw=2, ms=6, label='Mutual information')
    ax.set(xticks=list(n), ylim=(0,.7), xlabel='Required proofreading steps', ylabel='Information in completion outcome (bits)')
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e5e5e5')
    ay=ax.twinx()
    b1,=ay.plot(n,[log2(x/y)/log2(10) for x,y in zip(a,b)],'--s',color='#555555',lw=2,ms=5,label='Agonist/self completion ratio')
    ay.set(ylim=(0,8.8), yticks=range(1,9), ylabel='Agonist/self completion ratio (log scale)')
    ay.set_yticklabels([rf'$10^{{{i}}}$' for i in n])
    ax.legend(handles=[a1,b1],loc='lower left',facecolor='white',framealpha=.94,edgecolor='none')
    fig.tight_layout()
    fig.savefig(args.output,dpi=256)
    print([round(x,6) for x in mi])
if __name__=="__main__":
    main()
