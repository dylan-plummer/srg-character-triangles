"""Clique numbers of the 768 and 672 witnesses (igraph / Cliquer), one process per graph."""
import sys, time, networkx as nx, igraph as ig
from multiprocessing import Pool
W = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'constructions') + '/'
FILES = [W + 'srg768_182_20261212/srg768_182_' + c + '.g6' for c in 'ABC'] + [W + 'srg768_177_20261212/extended182.g6'] + \
        [W + 'srg768_177_20261212/srg768_177_' + c + '.g6' for c in 'AB'] + [W + 'srg672_183_20261212/srg672_183_' + c + '.g6' for c in 'ABCDE']
def om(path):
    G = nx.from_graph6_bytes(open(path, 'rb').read().strip())
    t = time.time(); w = ig.Graph(G.number_of_nodes(), list(G.edges())).clique_number()
    return path.split('/')[-2] + '/' + path.split('/')[-1], w, round(time.time() - t)
if __name__ == '__main__':
    with Pool(6) as p:
        for r in p.imap(om, FILES): print(*r, flush=True)
