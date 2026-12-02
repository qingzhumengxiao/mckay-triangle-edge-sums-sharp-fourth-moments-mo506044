# Sharp fourth moments of triangle edge sums for every complete graph

For each triangle, sum its three real edge weights. We determine the largest possible sum of fourth powers of those triangle sums divided by the square of their sum of squares. The result covers every graph size and, by taking complements, the corresponding problem for subsets of size three less than the number of vertices. Brendan McKay's original question also allows other subset sizes.

The maximum is 1 for three through five vertices, 71/124 for six, and an explicitly specified algebraic number for each size from seven through twelve. For every size v at least thirteen it is 1/(v−2), attained precisely by assigning a nonzero weight to a single edge. The sharp six-vertex constant and an example were already proved by holoiii. The threshold at thirteen was previously observed numerically. The papers identify other prior results and the corresponding authors.

[English paper](all-triangles-en.md) · [中文论文](所有顶点数的三角形锐常数.md) · [English threshold proof](triple-threshold-en.md) · [阈值证明](三角形单边最优阈值.md) · [McKay's original question](https://mathoverflow.net/questions/506044) · [Six-vertex equality classification and its Lean proof](https://github.com/qingzhumengxiao/six-vertex-triangle-edge-sums-fourth-moment-extremizers)

Run `python verify_small_triples.py` and `python verify_triple_threshold.py` with standard Python 3.11+ and assertions enabled. These validate the exact quartic identities, candidate weightings, and compressed matrix certificates. For a second implementation install SymPy 1.14.0 and run `python audit_triangle_gram.py` and `python audit_small_triangle_grams.py`. These use polarization, a characteristic polynomial for thirteen vertices, and interval LDL elimination for seven through twelve vertices. The full proof combines the certificates with the written reduction to the stabilizer of four vertices, the induced-subset averaging argument, and complementation. [External reproduction runs](https://github.com/qingzhumengxiao/mckay-triangle-edge-sums-sharp-fourth-moments-mo506044/actions/workflows/verify.yml)

Prepared in an OpenAI Codex research session for qingzhumengxiao.
