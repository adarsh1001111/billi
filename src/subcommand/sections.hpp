#pragma once
#include<unordered_map>
#include<unordered_set>
#include "../include/commons.hpp"

// ******************************************************************************************************************************************************
// **** Section summaries (exact panbubble detection without re-walking) ****
// ******************************************************************************************************************************************************
extern vector<vector<pii>> g_compacted; // (neighbor, gray edge id); the black edge to dual[v] has id -1
extern vector<int> tip_start;           // per component: gray edge ids >= tip_start are the artificial tip edges
extern vector<int> biedged_connected_comp; // component of a vertex

// forward = crossing a node from its upper side (nearer the root) to its lower side, i.e. left -> right along a chain
struct SectionSummary{
    bool P;  // left entry reaches right exit
    bool LL; // left entry reaches left exit  (left turn-around)
    bool RR; // right entry reaches right exit (right turn-around)
    bool c[4][4]; // c[A][B]: A bit0 = left entry active, bit1 = right entry active; B bit0 = left exit counts, bit1 = right exit counts
};

struct Section{
    int oL, lL; // left end node: upper side oL, lower side lL
    int oR, lR; // right end node: upper side oR, lower side lR
    vector<int> skeleton;        // vertices of the section that lie in no child section
    vector<vector<int>> chains;  // child chains: ids of consecutive child sections, in order from the root
    bool poisoned;               // contains a bridge-like node that is not on the tree path between the end nodes
    SectionSummary sm;
};
inline vector<Section> sections; // must be filled smallest section first (children before parents)

inline bool gene_ok(bool rx, bool ry, bool cx, bool cy){
    // rx / ry: a direction of the node is reached from an active entry (blue)
    // cx / cy: that direction reaches a counted exit (orange)
    // consistent = untouched, or some direction is both blue and orange
    return !((rx || ry || cx || cy) && !((rx && cx) || (ry && cy)));
}

inline vector<char> reach(vector<vector<int>>& adj, const vector<int>& src){
    vector<char> seen(adj.size(), 0);
    vector<int> st;
    for(int s: src) if(!seen[s]){ seen[s] = 1; st.pb(s); }
    while(!st.empty()){
        int u = st.back(); st.rb();
        for(int w: adj[u]) if(!seen[w]){ seen[w] = 1; st.pb(w); }
    }
    return seen;
}

// Summarize one section. A crossing is identified by the vertex it starts from: crossing x = leave x's side, arrive at dual[x].
// Arc x -> y iff a gray edge joins dual[x] and y. Children are replaced by gadgets, so no child interior is walked again.
inline void summarize_section(int id){
    Section& X = sections[id];
    unordered_set<int> inSk(X.skeleton.begin(), X.skeleton.end());
    int tip_lim = tip_start[biedged_connected_comp[X.oL]];

    struct Gadget{ bool P, LL, RR; int Ain, Aout, Zout, Zin; vector<int>* ch; };
    vector<Gadget> gad;
    for(vector<int>& ch: X.chains){
        Gadget g; g.ch = &ch; g.LL = false; g.RR = false;
        bool pre = true, suf = true;
        for(int k: ch){ g.LL = g.LL || (pre && sections[k].sm.LL); pre = pre && sections[k].sm.P; }
        for(int t = (int)ch.size() - 1; t >= 0; t--){ g.RR = g.RR || (suf && sections[ch[t]].sm.RR); suf = suf && sections[ch[t]].sm.P; }
        g.P = pre;
        g.Ain = sections[ch[0]].oL;       g.Aout = sections[ch[0]].lL;
        g.Zout = sections[ch.back()].oR;  g.Zin = sections[ch.back()].lR;
        gad.pb(g);
    }

    // local crossing graph
    unordered_map<int, int> idx;
    vector<int> verts;
    auto node = [&](int v){ auto it = idx.find(v); if(it != idx.end()) return it->S; int k = verts.size(); idx[v] = k; verts.pb(v); return k; };
    for(int v: X.skeleton) node(v);
    node(X.oL); node(X.lR);
    for(Gadget& g: gad){ node(g.Aout); node(g.Zout); }
    int m = verts.size();
    vector<vector<int>> succ(m), pred(m);
    auto arc = [&](int a, int b){ succ[a].pb(b); pred[b].pb(a); };
    for(int a = 0; a < m; a++){
        int d = dual[verts[a]];
        if(!inSk.count(d)) continue; // crossing ends outside the skeleton: a sink or a gadget port
        for(pii& e: g_compacted[d]){
            if(e.S == -1 || e.S >= tip_lim) continue; // real gray edges only
            assert(idx.count(e.F));
            arc(a, idx[e.F]);
        }
    }
    for(Gadget& g: gad){
        int Ain = idx[g.Ain], Aout = idx[g.Aout], Zout = idx[g.Zout], Zin = idx[g.Zin];
        if(g.P){ arc(Ain, Zout); arc(Zin, Aout); }
        if(g.LL) arc(Ain, Aout);
        if(g.RR) arc(Zin, Zout);
    }

    // ports: INL = cross left node forward, OUTL = backward, INR = cross right node backward, OUTR = forward
    int INL = idx[X.oL], OUTL = idx[X.lL], OUTR = idx[X.oR], INR = idx[X.lR];
    vector<char> fL = reach(succ, {INL}), fR = reach(succ, {INR});
    SectionSummary& s = X.sm;
    s.P = fL[OUTR];
    assert((bool)fR[OUTL] == s.P); // skew-symmetry: the reverse of a walk is a walk
    s.LL = fL[OUTL];
    s.RR = fR[OUTR];

    for(int A = 0; A < 4; A++){
        vector<int> srcs; if(A & 1) srcs.pb(INL); if(A & 2) srcs.pb(INR);
        vector<char> R = reach(succ, srcs);              // blue: reached from an active entry
        for(int B = 0; B < 4; B++){
            vector<int> dst; if(B & 1) dst.pb(OUTL); if(B & 2) dst.pb(OUTR);
            vector<char> C = reach(pred, dst);           // orange: reaches a counted exit
            bool good = true;
            for(int a = 0; a < m && good; a++){          // (1) nodes of the skeleton
                int v = verts[a], d = dual[v];
                if(v < d && inSk.count(v) && inSk.count(d)){ int b = idx[d]; good = gene_ok(R[a], R[b], C[a], C[b]); } // both sides inside: not an end node
            }
            for(Gadget& g: gad){                         // (2) child chains
                if(!good) break;
                int Ain = idx[g.Ain], Aout = idx[g.Aout], Zin = idx[g.Zin], Zout = idx[g.Zout];
                good = gene_ok(R[Ain], R[Aout], C[Ain], C[Aout]) && gene_ok(R[Zin], R[Zout], C[Zin], C[Zout]);
                if(!good) break;
                int q = g.ch->size(); // small search along the chain: X_t = 2t, Y_t = 2t+1 (t = 0..q) are the two directions of chain node t
                vector<vector<int>> ca(2 * (q + 1)), cb(2 * (q + 1));
                for(int t = 0; t < q; t++){
                    SectionSummary& cs = sections[(*g.ch)[t]].sm;
                    auto ar = [&](int u, int w){ ca[u].pb(w); cb[w].pb(u); };
                    if(cs.P){ ar(2 * t, 2 * t + 2); ar(2 * t + 3, 2 * t + 1); }
                    if(cs.LL) ar(2 * t, 2 * t + 1);
                    if(cs.RR) ar(2 * t + 3, 2 * t + 2);
                }
                vector<int> sR, sC;
                if(R[Ain]) sR.pb(0);
                if(R[Zin]) sR.pb(2 * q + 1);
                if(C[Aout]) sC.pb(1);
                if(C[Zout]) sC.pb(2 * q);
                vector<char> cR = reach(ca, sR), cC = reach(cb, sC);
                for(int t = 1; t < q; t++) if(!gene_ok(cR[2 * t], cR[2 * t + 1], cC[2 * t], cC[2 * t + 1])) good = false;
                for(int t = 0; t < q; t++){ // every child must be consistent at the setting it actually sees
                    int Aa = (cR[2 * t] ? 1 : 0) | (cR[2 * t + 3] ? 2 : 0);
                    int Bb = (cC[2 * t + 1] ? 1 : 0) | (cC[2 * t + 2] ? 2 : 0);
                    if(!sections[(*g.ch)[t]].sm.c[Aa][Bb]) good = false;
                }
            }
            s.c[A][B] = good;
        }
    }
}

// Minimal panbubbles of one chain. ids = section ids of the chain, in order from the root. Returns pairs (i, j):
// chain nodes i < j, the candidate consisting of sections i .. j-1. A poisoned section counts as cannot pass.
inline vector<pii> enumerate_chain(vector<int>& ids){
    int k = ids.size();
    const int INF = 1e9;
    vector<int> pn(k + 1, 0), ell(k + 1, -1), nrr(k + 2, INF), LLpos, RRpos;
    vector<vector<int>> bad(4, vector<int>(k + 1, 0)); // bad[t][m]: sections before m whose c entry is false at type t = (alpha, beta), t = alpha + 2*beta
    for(int m = 0; m < k; m++){
        Section& sc = sections[ids[m]];
        pn[m + 1] = pn[m] + ((sc.sm.P && !sc.poisoned) ? 0 : 1);
        for(int t = 0; t < 4; t++){ int a = t & 1, b = t >> 1; bad[t][m + 1] = bad[t][m] + (sc.sm.c[1 | (2 * a)][2 | b] ? 0 : 1); }
        if(sc.sm.LL) LLpos.pb(m);
        if(sc.sm.RR) RRpos.pb(m);
    }
    for(int j = 1; j <= k; j++) ell[j] = sections[ids[j - 1]].sm.LL ? j - 1 : ell[j - 1]; // last LL section before chain node j
    for(int i = k - 1; i >= 0; i--) nrr[i] = sections[ids[i]].sm.RR ? i : nrr[i + 1];     // first RR section at or after chain node i
    auto range_ok = [&](int t, int lo, int hi){ return lo > hi || bad[t][hi + 1] - bad[t][lo] == 0; };
    auto valid = [&](int i, int j){ // O(1): is candidate (i, j) a panbubble before the minimality rule?
        if(pn[j] - pn[i] > 0) return false;
        int L = ell[j], R = nrr[i]; // section m has alpha = 1 iff m < L, beta = 1 iff m > R
        return range_ok(0, max(i, L), min(j - 1, R)) && range_ok(1, i, min({j - 1, L - 1, R}))
            && range_ok(2, max({i, L, R + 1}), j - 1) && range_ok(3, max(i, R + 1), min(j - 1, L - 1));
    };
    vector<int> first(k, -1), last(k + 1, -1);
    for(int i = 0; i < k; i++){ // first valid end for start i: only i+1 and (LL section)+1 need testing
        if(valid(i, i + 1)){ first[i] = i + 1; continue; }
        for(int L: LLpos) if(L >= i + 1 && L + 1 <= k && valid(i, L + 1)){ first[i] = L + 1; break; }
    }
    for(int j = 1; j <= k; j++){ // last valid start for end j: only j-1 and the RR sections need testing
        if(valid(j - 1, j)){ last[j] = j - 1; continue; }
        for(int t = (int)RRpos.size() - 1; t >= 0; t--){ int R = RRpos[t]; if(R <= j - 2 && valid(R, j)){ last[j] = R; break; } }
    }
    vector<pii> out;
    for(int i = 0; i < k; i++) if(first[i] != -1 && last[first[i]] == i) out.pb({i, first[i]});
    return out;
}

// ******************************************************************************************************************************************************
// **** Building the sections from canonical_sese and reporting the panbubbles (replaces the (i, j) loops and the mark_nodes passes for panbubbles) ****
// ******************************************************************************************************************************************************
extern map<pii, vector<pii>> canonical_sese; // key -> consecutive canonical pairs {lower side of the shallower node, upper side of the deeper node}, deepest first
extern vector<int> entry_time, exit_time, black_edge_id;
extern vector<bool> is_bridge_like; // by black_edge_id: bracket set empty (or only a parallel gray edge). Unlike is_bridge it ignores can_end. Set in sese().

struct FoundBubble{ pii rs; int size; }; // rs = {lower side of the left end node, upper side of the right end node}, as the old loop built it; size = number of vertices inside

inline vector<FoundBubble> find_panbubbles_sections(){
    sections.clear();
    int V = dual.size();

    // vertices in DFS entry order; the subtree of u is a contiguous range of ranks
    vector<int> byEntry;
    for(int v = 0; v < V; v++) if(dual[v] != -1) byEntry.pb(v);
    sort(byEntry.begin(), byEntry.end(), [&](int x, int y){ return entry_time[x] < entry_time[y]; });
    int N = byEntry.size();
    vector<int> rk(V, -1), ent(N);
    for(int i = 0; i < N; i++){ rk[byEntry[i]] = i; ent[i] = entry_time[byEntry[i]]; }
    auto last_rank = [&](int u){ return (int)(lower_bound(ent.begin(), ent.end(), exit_time[u]) - ent.begin()) - 1; };
    auto lower_br = [&](int v){ return entry_time[v] > entry_time[dual[v]] && is_bridge_like[black_edge_id[v]]; }; // v is the lower side of a bridge-like node

    // prefix counts of bridge-like nodes over ranks, and along the root path of each vertex
    vector<int> pre(N + 1, 0), cnt_root(V, 0), stk;
    for(int i = 0; i < N; i++){
        int v = byEntry[i];
        while(!stk.empty() && exit_time[stk.back()] < entry_time[v]) stk.rb();
        int p = stk.empty() ? -1 : stk.back();
        stk.pb(v);
        int b = lower_br(v) ? 1 : 0;
        pre[i + 1] = pre[i] + b;
        cnt_root[v] = (p == -1 ? 0 : cnt_root[p]) + b;
    }

    // one section per canonical pair; a run is a maximal contiguous part of one class (same contiguity test as the old loop)
    struct Raw{ int lL, oL, oR, lR, a, b, c, d, size; }; // section vertices = ranks [a, b] minus ranks [c, d]
    vector<Raw> raw;
    vector<vector<int>> runs;
    for(auto& kv : canonical_sese){
        vector<pii>& vec = kv.S;
        vector<int> cur;
        for(int x = 0; x < (int)vec.size(); x++){
            bool linked = (x == 0) || dual[vec[x].S] == vec[x - 1].F;
            if(!linked && !cur.empty()){ runs.pb(cur); cur.clear(); }
            Raw r;
            r.lL = vec[x].F; r.oL = dual[r.lL]; r.oR = vec[x].S; r.lR = dual[r.oR];
            r.a = rk[r.lL]; r.b = last_rank(r.lL); r.c = rk[r.lR]; r.d = last_rank(r.lR);
            if(r.lL == r.lR || r.c < r.a || r.c > r.b){ // right end node not below the left one: not a section (the old loop skipped it with root_leaf_path)
                if(!cur.empty()){ runs.pb(cur); cur.clear(); }
                continue;
            }
            r.size = (r.b - r.a + 1) - (r.d - r.c + 1);
            raw.pb(r); cur.pb(raw.size() - 1);
        }
        if(!cur.empty()) runs.pb(cur);
    }

    // sections smallest first
    int M = raw.size();
    vector<int> ord(M), nid(M);
    for(int i = 0; i < M; i++) ord[i] = i;
    sort(ord.begin(), ord.end(), [&](int x, int y){ return raw[x].size != raw[y].size ? raw[x].size < raw[y].size : x < y; });
    for(int i = 0; i < M; i++) nid[ord[i]] = i;
    sections.resize(M);
    for(int f = 0; f < M; f++){
        Raw& r = raw[ord[f]]; Section& X = sections[f];
        X.oL = r.oL; X.lL = r.lL; X.oR = r.oR; X.lR = r.lR;
        int bridges_in = (pre[r.b + 1] - pre[r.a]) - (pre[r.d + 1] - pre[r.c]) - (lower_br(r.lL) ? 1 : 0); // bridge-like nodes with both sides inside
        int on_path = cnt_root[r.oR] - cnt_root[r.lL];                                                  // those lying on the tree path between the end nodes are allowed
        X.poisoned = bridges_in - on_path > 0;
        if(X.poisoned){ X.sm.P = X.sm.LL = X.sm.RR = false; for(int A = 0; A < 4; A++) for(int B = 0; B < 4; B++) X.sm.c[A][B] = false; }
    }

    // nesting: sweep over sections by the rank of lL; the parent is the innermost open section whose vertex set contains lL
    vector<int> sw(M), par(M, -1), open;
    for(int f = 0; f < M; f++) sw[f] = f;
    sort(sw.begin(), sw.end(), [&](int x, int y){ Raw& A = raw[ord[x]]; Raw& B = raw[ord[y]]; return A.a != B.a ? A.a < B.a : A.size > B.size; });
    for(int f : sw){
        if(sections[f].poisoned) continue; // a poisoned section is never summarized and never a parent or child
        Raw& X = raw[ord[f]];
        while(!open.empty() && X.a > raw[ord[open.back()]].b) open.rb();
        for(int t = (int)open.size() - 1; t >= 0; t--){
            Raw& Y = raw[ord[open[t]]];
            if(X.a < Y.c || X.a > Y.d){ par[f] = open[t]; break; } // lL of X is not in the hole of Y
        }
        if(par[f] != -1) assert(raw[ord[par[f]]].size > X.size);
        open.pb(f);
    }
    vector<vector<int>> kids(M);
    for(int f = 0; f < M; f++) if(par[f] != -1) kids[par[f]].pb(f);

    // child chains: consecutive sections of one run with the same parent, listed from the root side
    vector<vector<int>> run_ids;
    for(auto& r : runs){
        vector<int> ids;
        for(int x : r) ids.pb(nid[x]);
        run_ids.pb(ids);
        int t = 0, len = ids.size();
        while(t < len){
            int p = par[ids[t]], u = t;
            while(u + 1 < len && par[ids[u + 1]] == p) u++;
            if(p != -1){ vector<int> ch; for(int w = u; w >= t; w--) ch.pb(ids[w]); sections[p].chains.pb(ch); }
            t = u + 1;
        }
    }

    // skeleton = section vertices minus child vertices, by interval difference (cost: skeleton size + number of children)
    for(int f = 0; f < M; f++){
        if(sections[f].poisoned) continue;
        Raw& r = raw[ord[f]];
        vector<pii> A, B;
        if(r.c - 1 >= r.a) A.pb({r.a, r.c - 1});
        if(r.b >= r.d + 1) A.pb({r.d + 1, r.b});
        for(int k : kids[f]){
            Raw& y = raw[ord[k]];
            if(y.c - 1 >= y.a) B.pb({y.a, y.c - 1});
            if(y.b >= y.d + 1) B.pb({y.d + 1, y.b});
        }
        sort(B.begin(), B.end());
        size_t j = 0;
        for(pii& iv : A){
            int cur = iv.F;
            while(j < B.size() && B[j].S < iv.F) j++;
            while(j < B.size() && B[j].F <= iv.S){
                for(int q = cur; q < B[j].F; q++) sections[f].skeleton.pb(byEntry[q]);
                cur = max(cur, B[j].S + 1);
                j++;
            }
            for(int q = cur; q <= iv.S; q++) sections[f].skeleton.pb(byEntry[q]);
        }
    }

    for(int f = 0; f < M; f++) if(!sections[f].poisoned) summarize_section(f);

    struct Hit{ int run, old_start; FoundBubble fb; };
    vector<Hit> hits;
    for(int r = 0; r < (int)run_ids.size(); r++){
        int len = run_ids[r].size();
        vector<int> chain(run_ids[r].rbegin(), run_ids[r].rend()); // root -> leaf
        for(pii e : enumerate_chain(chain)){
            Hit h; h.run = r; h.old_start = len - e.S; // index the old loop used for the deeper end
            h.fb.rs = {sections[chain[e.F]].lL, sections[chain[e.S - 1]].oR};
            h.fb.size = 0;
            for(int m = e.F; m < e.S; m++) h.fb.size += raw[ord[chain[m]]].size;
            hits.pb(h);
        }
    }
    sort(hits.begin(), hits.end(), [](const Hit& x, const Hit& y){ return x.run != y.run ? x.run < y.run : x.old_start < y.old_start; });
    vector<FoundBubble> out;
    for(Hit& h : hits) out.pb(h.fb);
    return out;
}