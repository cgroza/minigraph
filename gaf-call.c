#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include "gfa-priv.h"
#include "ggen.h"
#include "kstring.h"

typedef struct {
	uint32_t v;
	int32_t st, en, ps, pe;
	int is_query;
	char ori;
	char *name;
} gaf_step_t;

typedef struct {
	int32_t mapq, qspan, glen, strand, qs, qe;
	int divergent;
	char *walk, *qname;
} gaf_call_t;

static void gaf_steps_destroy(int32_t n, gaf_step_t *a)
{
	int32_t i;
	for (i = 0; i < n; ++i) free(a[i].name);
	free(a);
}

static int32_t gaf_parse_path(const gfa_t *g, const char *path, gaf_step_t **steps_)
{
	int32_t n = 0, m = 0, plen = 0;
	gaf_step_t *steps = 0;
	const char *p = path;
	while (*p) {
		const char *name_st, *name_en;
		char *end;
		gaf_step_t *s;
		int32_t sid = -1;
		if (*p != '>' && *p != '<') goto fail;
		if (n == m) GFA_EXPAND(steps, m);
		s = &steps[n];
		memset(s, 0, sizeof(*s));
		s->ori = *p++;
		name_st = p;
		while (*p && *p != '>' && *p != '<' && *p != ':') ++p;
		name_en = p;
		if (name_en == name_st) goto fail;
		s->name = gfa_strndup(name_st, name_en - name_st);
		s->is_query = strncmp(s->name, "q#", 2) == 0;
		if (!s->is_query) {
			sid = gfa_name2id(g, s->name);
			if (sid < 0) goto fail;
			s->v = (uint32_t)sid<<1 | (s->ori == '<');
		}
		if (*p == ':') {
			long st, en;
			st = strtol(p + 1, &end, 10);
			if (end == p + 1 || *end != '-') goto fail;
			en = strtol(end + 1, &end, 10);
			if (end == 0 || en < st || (*end && *end != '>' && *end != '<')) goto fail;
			s->st = st, s->en = en, p = end;
		} else if (!s->is_query) {
			s->st = 0, s->en = g->seg[sid].len;
		} else goto fail;
		if (!s->is_query && s->en > g->seg[sid].len) goto fail;
		s->ps = plen, s->pe = plen + (s->en - s->st);
		plen = s->pe;
		++n;
	}
	*steps_ = steps;
	return n;

fail:
	gaf_steps_destroy(n + (n < m && steps[n].name != 0), steps);
	*steps_ = 0;
	return -1;
}

static int32_t gaf_path_to_query(const char *cigar, int32_t target, int32_t q0, int end_side)
{
	const char *p = cigar;
	int32_t q = q0, t = 0, answer = target == 0? q0 : -1;
	while (*p) {
		char *end;
		long len = strtol(p, &end, 10);
		int cq, ct;
		char op;
		if (end == p || len <= 0 || *end == 0) return -1;
		op = *end++;
		cq = op != 'D' && op != 'N';
		ct = op != 'I' && op != 'S';
		if (ct && target >= t && target < t + len)
			return cq? q + (target - t) : q;
		if (cq) q += len;
		if (ct) t += len;
		if (t == target) {
			answer = q;
			if (!end_side) return answer;
		}
		if (t > target) break;
		p = end;
	}
	return answer;
}

static int gaf_step_ends_vertex(const gfa_t *g, const gaf_step_t *s)
{
	int32_t len = g->seg[s->v>>1].len;
	return (s->v&1)? s->st == 0 : s->en == len;
}

static int gaf_step_starts_vertex(const gfa_t *g, const gaf_step_t *s)
{
	int32_t len = g->seg[s->v>>1].len;
	return (s->v&1)? s->en == len : s->st == 0;
}

static int gaf_has_arc(const gfa_t *g, uint32_t v, uint32_t w)
{
	uint32_t i, n = gfa_arc_n(g, v);
	const gfa_arc_t *a = gfa_arc_a(g, v);
	for (i = 0; i < n; ++i)
		if (a[i].w == w) return 1;
	return 0;
}

static int gaf_transition_known(const gfa_t *g, const gaf_step_t *a, const gaf_step_t *b)
{
	if (a->is_query || b->is_query) return 0;
	if (a->v == b->v)
		return (a->v&1)? a->st == b->en : a->en == b->st;
	if (!gaf_step_ends_vertex(g, a) || !gaf_step_starts_vertex(g, b)) return 0;
	return gaf_has_arc(g, a->v, b->v);
}

static char *gaf_make_walk(const gfa_t *g, int32_t st, int32_t en, const gaf_step_t *steps, int32_t *glen)
{
	int32_t i;
	kstring_t out = {0,0,0};
	*glen = 0;
	for (i = st; i < en; ++i) {
		const gaf_step_t *s = &steps[i];
		*glen += s->en - s->st;
		if (s->is_query) {
			ksprintf(&out, "%c%s:%d-%d", s->ori, s->name, s->st, s->en);
		} else {
			int32_t len = g->seg[s->v>>1].len;
			ksprintf(&out, "%c%s", s->ori, s->name);
			if (s->st != 0 || s->en != len)
				ksprintf(&out, ":%d-%d", s->st, s->en);
		}
	}
	if (out.l == 0) kputc('*', &out);
	return out.s;
}

static void gaf_call_update(gaf_call_t *call, int32_t mapq, int32_t qspan, int32_t glen, int32_t strand, int32_t qs, int32_t qe,
							int divergent, char *walk, const char *qname)
{
	if (call->walk && (call->mapq > mapq ||
		(call->mapq == mapq && call->qspan > qspan) ||
		(call->mapq == mapq && call->qspan == qspan && call->divergent >= divergent))) {
		free(walk);
		return;
	}
	free(call->walk);
	free(call->qname);
	call->mapq = mapq, call->qspan = qspan, call->glen = glen, call->strand = strand;
	call->qs = qs, call->qe = qe, call->divergent = divergent, call->walk = walk, call->qname = gfa_strdup(qname);
}

static int gaf_call_record(const gfa_t *g, int32_t n_bb, const gfa_bubble_t *bb, int32_t *src_bid, const char *qname,
						   int32_t qst, int32_t qen, int32_t mapq, const char *path, const char *cigar, gaf_call_t *calls)
{
	int32_t i, j, k, n_steps;
	gaf_step_t *steps = 0;
	n_steps = gaf_parse_path(g, path, &steps);
	if (n_steps < 0) {
		fprintf(stderr, "[E::%s] GAF path for \"%s\" is not in --vc vertex coordinates: %s\n", __func__, qname, path);
		return -1;
	}
	for (i = 0; i < n_steps; ++i) {
		const gaf_step_t *s = &steps[i];
		const gfa_bubble_t *b;
		int32_t bid, sink, qs, qe, glen, strand;
		int divergent = 0;
		char *walk;
		if (s->is_query || !gaf_step_ends_vertex(g, s)) continue;
		bid = src_bid[s->v];
		if (bid < 0 || bid >= n_bb) continue;
		b = &bb[bid];
		if (s->v == b->v[0])
			sink = b->v[b->n_seg - 1], strand = 1;
		else
			sink = b->v[0]^1, strand = -1;
		for (j = i + 1; j < n_steps; ++j)
			if (!steps[j].is_query && steps[j].v == (uint32_t)sink && gaf_step_starts_vertex(g, &steps[j]))
				break;
		if (j == n_steps) continue;
		qs = gaf_path_to_query(cigar, s->pe, qst, 0);
		qe = gaf_path_to_query(cigar, steps[j].ps, qst, 1);
		if (qs < qst || qe < qs || qe > qen) continue;
		for (k = i; k < j; ++k)
			if (!gaf_transition_known(g, &steps[k], &steps[k + 1])) {
				divergent = 1;
				break;
			}
		walk = gaf_make_walk(g, i + 1, j, steps, &glen);
		gaf_call_update(&calls[bid], mapq, qe - qs, glen, strand, qs, qe, divergent, walk, qname);
		i = j - 1;
	}
	gaf_steps_destroy(n_steps, steps);
	return 0;
}

int mg_call_gaf(const gfa_t *g, const char *fn)
{
	FILE *fp;
	char *line = 0;
	size_t cap = 0;
	ssize_t l;
	int32_t i, n_bb, *src_bid;
	gfa_bubble_t *bb;
	gaf_call_t *calls;
	int ret = 0;

	if ((fp = fopen(fn, "r")) == 0) {
		fprintf(stderr, "[E::%s] failed to open GAF file \"%s\"\n", __func__, fn);
		return -1;
	}
	bb = gfa_bubble(g, &n_bb);
	GFA_CALLOC(calls, n_bb);
	GFA_MALLOC(src_bid, gfa_n_vtx(g));
	for (i = 0; i < (int32_t)gfa_n_vtx(g); ++i) src_bid[i] = -1;
	for (i = 0; i < n_bb; ++i) {
		src_bid[bb[i].v[0]] = i;
		src_bid[bb[i].v[bb[i].n_seg - 1]^1] = i;
	}

	while ((l = getline(&line, &cap, fp)) >= 0) {
		char *fields[64], *p, *cigar = 0;
		int32_t n = 0, j, qst, qen, mapq;
		int secondary = 0;
		if (l == 0 || line[0] == '#') continue;
		if (line[l - 1] == '\n') line[--l] = 0;
		fields[n++] = line;
		for (p = line; *p && n < 64; ++p)
			if (*p == '\t') *p = 0, fields[n++] = p + 1;
		if (n < 12) {
			fprintf(stderr, "[E::%s] malformed GAF line with %d fields\n", __func__, n);
			ret = -1;
			break;
		}
		for (j = 12; j < n; ++j) {
			if (strncmp(fields[j], "cg:Z:", 5) == 0) cigar = fields[j] + 5;
			else if (strcmp(fields[j], "tp:A:S") == 0) secondary = 1;
		}
		if (secondary) continue;
		if (cigar == 0) {
			fprintf(stderr, "[E::%s] GAF record for \"%s\" has no cg:Z CIGAR\n", __func__, fields[0]);
			ret = -1;
			break;
		}
		qst = strtol(fields[2], 0, 10);
		qen = strtol(fields[3], 0, 10);
		mapq = strtol(fields[11], 0, 10);
		if (fields[4][0] != '+') {
			fprintf(stderr, "[E::%s] GAF record for \"%s\" is not in forward-query orientation\n", __func__, fields[0]);
			ret = -1;
			break;
		}
		if (gaf_call_record(g, n_bb, bb, src_bid, fields[0], qst, qen, mapq, fields[5], cigar, calls) < 0) {
			ret = -1;
			break;
		}
	}

	if (ret == 0) {
		for (i = 0; i < n_bb; ++i) {
			const gfa_bubble_t *b = &bb[i];
			const gaf_call_t *c = &calls[i];
			printf("%s\t%d\t%d\t%c%s\t%c%s\t", g->sseq[b->snid].name, b->ss, b->se,
				   "><"[b->v[0]&1], g->seg[b->v[0]>>1].name,
				   "><"[b->v[b->n_seg-1]&1], g->seg[b->v[b->n_seg-1]>>1].name);
			if (c->walk)
				printf("%s:%d:%c:%s:%d:%d\t%s\n", c->walk, c->glen, c->strand > 0? '+' : '-', c->qname, c->qs, c->qe,
					   c->divergent? "divergent" : "known");
			else
				puts(".\tmissing");
		}
	}

	for (i = 0; i < n_bb; ++i) {
		free(bb[i].v);
		free(calls[i].walk);
		free(calls[i].qname);
	}
	free(bb);
	free(calls);
	free(src_bid);
	free(line);
	fclose(fp);
	return ret;
}
