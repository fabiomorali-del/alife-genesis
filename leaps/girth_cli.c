/* Verificador de girth compilado.
 *
 * Gargalo nomeado pelo autor do Leaps in Bounds (notes/cage.md, "Untried"):
 *   "Faster compiled checking would make the remaining large
 *    generalized-polygon graphs certifiable."
 *
 * O certificado cage-16-11-upper-2072063.yml registra 49.048 s (13,6 h) para
 * 2.072.063 vertices -- acima do limite, entao o recorde NAO esta verificado.
 *
 * Uso:  ./girth_cli <n> <g> < arestas.txt
 *   arestas.txt: uma aresta "u v" (0-based) por linha, u != v.
 * Saida: "GIRTH <valor>", valor <= g, ou g+1 se nenhum ciclo <= g existe.
 *
 * ALGORITMO (por CAMADA, nao por distancia generica):
 * A formulacao ingenua "c = du + dist[w] + 1 quando w ja' foi visto" conta
 * falsos ciclos de comprimento 2, porque o pai de u esta' visto com
 * dist = du-1 e o caminho u->pai->u reutiliza a mesma aresta. O checker de
 * referencia evita isso por camadas, e este tambem:
 *
 *   - w na MESMA camada que u          -> ciclo 2*d+1
 *   - w ja' marcado para a camada d+1  -> ciclo 2*d+2  (dois pais)
 *   - w nao visitado                   -> vai para a camada d+1
 *
 * O pai de u esta' na camada d-1, que nao entra em nenhum dos dois casos.
 *
 * Memoria: O(n) para nivel + fila + carimbo. O checker de referencia aloca
 * uma tabela (grau_max x n) de vizinhos, O(d*n*8) -- nos grafos de 2M
 * vertices com d=16 isso e' 256 MB so' de tabela, e ele a percorre slot a
 * slot. Aqui o CSR e' percorrido direto.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "uso: %s <n> <g> < arestas.txt\n", argv[0]);
        return 2;
    }
    int64_t n = atoll(argv[1]);
    int64_t g = atoll(argv[2]);
    if (n <= 0 || g < 3) { fprintf(stderr, "n e g invalidos\n"); return 2; }

    size_t cap = 1 << 20, cnt = 0;
    int64_t *eu = malloc(cap * sizeof(int64_t));
    int64_t *ev = malloc(cap * sizeof(int64_t));
    if (!eu || !ev) { fprintf(stderr, "sem memoria\n"); return 3; }

    char line[256];
    while (fgets(line, sizeof line, stdin)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        long long a, b;
        if (sscanf(line, "%lld %lld", &a, &b) != 2) continue;
        if (a < 0 || b < 0 || a >= n || b >= n || a == b) {
            fprintf(stderr, "aresta invalida %lld %lld\n", a, b);
            return 4;
        }
        if (cnt == cap) {
            cap *= 2;
            eu = realloc(eu, cap * sizeof(int64_t));
            ev = realloc(ev, cap * sizeof(int64_t));
            if (!eu || !ev) { fprintf(stderr, "sem memoria\n"); return 3; }
        }
        eu[cnt] = a; ev[cnt] = b; cnt++;
    }
    int64_t m = (int64_t)cnt;

    int64_t *deg = calloc((size_t)n, sizeof(int64_t));
    if (!deg) { fprintf(stderr, "sem memoria\n"); return 3; }
    for (int64_t i = 0; i < m; i++) { deg[eu[i]]++; deg[ev[i]]++; }
    int64_t *indptr = malloc((size_t)(n + 1) * sizeof(int64_t));
    if (!indptr) { fprintf(stderr, "sem memoria\n"); return 3; }
    indptr[0] = 0;
    for (int64_t i = 0; i < n; i++) indptr[i + 1] = indptr[i] + deg[i];
    int64_t total = indptr[n];
    int64_t *indices = malloc((size_t)total * sizeof(int64_t));
    int64_t *fill = malloc((size_t)n * sizeof(int64_t));
    if (!indices || !fill) { fprintf(stderr, "sem memoria\n"); return 3; }
    memcpy(fill, indptr, (size_t)n * sizeof(int64_t));
    for (int64_t i = 0; i < m; i++) {
        int64_t a = eu[i], b = ev[i];
        indices[fill[a]++] = b;
        indices[fill[b]++] = a;
    }
    free(fill); free(eu); free(ev);

    /* nivel[v]: camada do v na BFS corrente; stamp marca se pertence a corrida */
    int64_t best = g + 1;
    int64_t *level = malloc((size_t)n * sizeof(int64_t));
    int64_t *queue = malloc((size_t)n * sizeof(int64_t));
    int64_t *stamp = malloc((size_t)n * sizeof(int64_t));
    if (!level || !queue || !stamp) { fprintf(stderr, "sem memoria\n"); return 3; }

    /* Paralelismo: BFS de cada vertice e' independente. Cada thread tem seus
     * proprios buffers e reporta o menor ciclo que achou. `best` e' reduzido
     * no fim; a poda `2d+1 >= best` usa o melhor global conhecido, que so'
     * pode encolher, entao nunca invalida uma poda (e' seguro). */
    int64_t best_global = g + 1;
#pragma omp parallel
    {
        int64_t *lv = level, *q = queue, *st = stamp;
#ifdef _OPENMP
        if (omp_get_num_threads() > 1) {
            lv = malloc((size_t)n * sizeof(int64_t));
            q = malloc((size_t)n * sizeof(int64_t));
            st = malloc((size_t)n * sizeof(int64_t));
        }
#endif
        if (!lv || !q || !st) {
#ifdef _OPENMP
#pragma omp critical
#endif
            { fprintf(stderr, "sem memoria (thread)\n"); }
        } else {
            for (int64_t i = 0; i < n; i++) st[i] = -1;
            int64_t cur = 0;
            int64_t best = g + 1;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
            for (int64_t s = 0; s < n; s++) {
                if (best == 3) continue;   /* ja' e' o minimo possivel */
                cur++;
                int64_t head = 0, tail = 1;
                q[0] = s;
                st[s] = cur;
                lv[s] = 0;
                while (head < tail) {
                    int64_t u = q[head++];
                    int64_t d = lv[u];
                    if (2 * d + 1 >= best) continue;
                    for (int64_t k = indptr[u]; k < indptr[u + 1]; k++) {
                        int64_t w = indices[k];
                        if (st[w] != cur) {
                            st[w] = cur;
                            lv[w] = d + 1;
                            q[tail++] = w;
                            continue;
                        }
                        int64_t lw = lv[w];
                        if (lw == d) {
                            int64_t c = 2 * d + 1;
                            if (c < best) best = c;
                        } else if (lw == d + 1) {
                            int64_t c = 2 * d + 2;
                            if (c < best) best = c;
                        }
                    }
                }
            }
#ifdef _OPENMP
#pragma omp critical
#endif
            { if (best < best_global) best_global = best; }
        }
#ifdef _OPENMP
        if (omp_get_num_threads() > 1) { free(lv); free(q); free(st); }
#endif
    }

    printf("GIRTH %lld\n", (long long)best_global);
    free(level); free(queue); free(stamp);
    free(deg); free(indptr); free(indices);
    return 0;
}
