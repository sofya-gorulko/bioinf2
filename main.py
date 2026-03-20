from collections import defaultdict


class Readed_gen:
    def __init__(self, gen, acc):
        self.gen = gen
        self.acc = acc
        self.len = len(gen)

class Reader:
    def __init__(self):
        pass

    def read(self, path):
        gens = []
        with open(path, 'r') as f:
            gen = None
            for line in f:
                if line[0] == '+' or line[0] == '@':
                    continue
                if gen is None:
                    gen = line.strip()
                else:
                    gens.append(Readed_gen(gen, line.strip()))
                    gen = None
        return gens

class DeBruijnGraph:
    def __init__(self, k):
        self.k = k
        self.nodes = set()
        self.graph = defaultdict(list)
        self.edges = defaultdict(int)

    def build(self, reads):
        edge_seqs = {}
        for read in reads:
            for i in range(len(read) - self.k):
                kmer1 = read[i:i + self.k]
                kmer2 = read[i + 1:i + self.k + 1]
                edge = (kmer1, kmer2)
                self.nodes.add(kmer1)
                self.nodes.add(kmer2)
                self.edges[edge] += 1
                edge_seqs[edge] = read[i:i + self.k + 1]
        for (kmer1, kmer2), cov in self.edges.items():
            self.graph[kmer1].append((kmer2, edge_seqs[(kmer1, kmer2)], cov))

    def save_gfa(self, path):
        with open(path, "w") as f:
            segment_ids = {}
            seg_id = 0
            for node in self.nodes:
                segment_ids[node] = seg_id
                f.write(f"S\t{seg_id}\t{node}\n")
                seg_id += 1
            for (u, v), cov in self.edges.items():
                id1 = segment_ids[u]
                id2 = segment_ids[v]
                f.write(f"L\t{id1}\t+\t{id2}\t+\t0M\tDP:f:{cov}\n")

class CompressedDBG:
    def __init__(self, dbg):
        self.k = dbg.k
        self.edges = dbg.edges
        self.graph =dbg.graph
        self.build_from_dbg(dbg)

    def build_from_dbg(self, dbg):
        in_deg = defaultdict(int)
        out_deg = defaultdict(int)
        for u in self.graph:
            for (v, _, _) in self.graph[u]:
                out_deg[u] += 1
                in_deg[v] += 1
        nods = set(dbg.nodes)
        while len(nods) > 0:
            start = nods.pop()
            if not(in_deg[start] != 1 and out_deg[start] == 1):
                continue
            v_s = []
            u = start
            gen = start
            covs = []
            while out_deg[u] == 1:
                f = u
                (u, gen_to, cov_to) = self.graph[u][0]
                gen += gen_to[self.k:]
                covs.append(cov_to)
                v_s.append(u)
                nods.discard(u)
                self.edges.pop((u, u), None)
            finish = v_s[-1]
            self.edges[(start, finish)] = 1
            self.graph[start].pop(0)
            self.graph[start].append((finish, gen, sum(covs)/len(covs)))

    def remove_tips(self, min_len=2):
        to_remove = []

        in_deg = defaultdict(int)
        out_deg = defaultdict(int)

        for u in self.graph:
            for (v, _, _) in self.graph[u]:
                out_deg[u] += 1
                in_deg[v] += 1

        for u in list(self.graph.keys()):
            for edge in self.graph[u]:
                v, seq, cov = edge

                if (out_deg[v] == 0 or in_deg[u] == 0) and len(seq) <= min_len:
                    to_remove.append((u, edge))

        for u, edge in to_remove:
            if edge in self.graph[u]:
                self.graph[u].remove(edge)

    def remove_low_coverage(self, min_cov=2):
        for u in list(self.graph.keys()):
            new_edges = []
            for (v, seq, cov) in self.graph[u]:
                if cov >= min_cov:
                    new_edges.append((v, seq, cov))
            self.graph[u] = new_edges

    def clean(self, min_len=2, min_cov=2):
        self.remove_tips(min_len)
        self.remove_low_coverage(min_cov)

    def rebuild(self, dbg):
        self.graph = dbg.graph
        self.build_from_dbg(dbg)

    def save_contigs(self, path):
        with open(path, "w") as f:
            i = 0
            for u in self.graph:
                for (v, seq, cov) in self.graph[u]:
                    f.write(f">contig_{i} len={len(seq)} cov={cov:.2f}\n")
                    f.write(seq + "\n")
                    i += 1

    def save_gfa(self, path):
        with open(path, "w") as f:
            segment_ids = {}
            seg_id = 0
            for u in self.graph:
                for (v, seq, cov) in self.graph[u]:
                    segment_ids[(u, v, seq)] = seg_id
                    f.write(f"S\t{seg_id}\t{seq}\tDP:f:{cov:.2f}\n")
                    seg_id += 1
            for u in self.graph:
                for (v, seq1, _) in self.graph[u]:
                    id1 = segment_ids[(u, v, seq1)]

                    if v not in self.graph:
                        continue

                    for (w, seq2, _) in self.graph[v]:
                        id2 = segment_ids[(v, w, seq2)]
                        f.write(f"L\t{id1}\t+\t{id2}\t+\t0M\n")


def assemble(reads, k):
    dbg = DeBruijnGraph(k)
    dbg.build(reads)
    cdbg = CompressedDBG(dbg)
    cdbg.clean(min_len=3, min_cov=2)
    cdbg = CompressedDBG(dbg)
    cdbg.save_contigs("contigs" + str(k)+".fasta")
    cdbg.save_gfa("graph" + str(k)+".gfa")

if __name__ == '__main__':
    reader = Reader()
    read_gens = reader.read('./ecoli_reads.fastq')
    gens = []
    for gen in read_gens:
        gens.append(gen.gen)
    for k in (3, 5, 7, 15, 21):
        assemble(gens, k)
