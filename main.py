"""Shortest Path Blitz solver.

One Dijkstra search per distinct query source, stopping as soon as every
distinct target of that source is settled.  Edges and heap entries are
packed into single integers (node ids fit in 15 bits because N <= 25000):

    edge  = (weight << 15) | head
    heap  = (distance << 15) | node

so the hot loops never allocate or compare tuples.  Distances stay exact
Python integers (answers can pass 2**53).

Three search flavours share the packed adjacency:

* few sources  -> distance list + packed binary heap;
* small weights (max edge weight <= 64) -> circular-bucket Dial search,
  which avoids heap logarithms on the many-ties graphs;
* many sources -> distance dict, so a fresh N-entry list is never built
  for each of hundreds of small searches.

Very large query counts are first deduplicated by (source, target) pair,
so repeated pairs are answered from a cache instead of being regrouped.
"""

from _heapq import heapify, heappop, heappush
from os import listdir

INF = 1 << 60


def main():
    name = listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    ints = list(map(int, data.split()))
    n, m, q = ints[0], ints[1], ints[2]
    edge_end = 3 + 3 * m
    sources = ints[edge_end::2]
    targets = ints[edge_end + 1::2]

    if m == 0:
        out = "\n".join(
            "0" if s == t else "-1" for s, t in zip(sources, targets)
        )
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(out.encode())
        return

    # Packed adjacency.  Parallel edges and self-loops are kept as-is;
    # neither can produce a wrong distance.
    adj = [[] for _ in range(n)]
    weights = ints[5:edge_end:3]
    for u, v, w in zip(ints[3:edge_end:3], ints[4:edge_end:3], weights):
        adj[u].append((w << 15) | v)
    del ints, data

    # Decide the query plan: deduplicate huge query lists by pair, else
    # group query indices by source.
    pair_cache = None
    if q > 20000:
        pairs = list(dict.fromkeys(zip(sources, targets)))
        if len(pairs) * 2 < q:
            pair_cache = {}
            plan_sources = [s for s, _ in pairs]
            plan_targets = [t for _, t in pairs]
        else:
            pairs = None
    else:
        pairs = None
    if pairs is None:
        plan_sources = sources
        plan_targets = targets
    groups = {}
    for i, s in enumerate(plan_sources):
        group = groups.get(s)
        if group is None:
            groups[s] = [i]
        else:
            group.append(i)
    answers = [0] * len(plan_sources)
    # The largest weight only matters for the few-source searches.
    max_weight = max(weights) if len(groups) <= 32 else 0
    del weights

    if len(groups) > 32:
        # Many sources, each reaching only a small part of the graph:
        # dict distances avoid O(sources * N) list initialisation.
        push = heappush
        pop = heappop
        for s, group in groups.items():
            wanted = {plan_targets[i] for i in group}
            remaining = len(wanted)
            dist = {s: 0}
            heap = [s]
            while heap:
                h = pop(heap)
                d = h >> 15
                u = h & 32767
                if d != dist.get(u, -1):
                    continue
                if u in wanted:
                    wanted.discard(u)
                    remaining -= 1
                    if remaining == 0:
                        break
                for edge in adj[u]:
                    v = edge & 32767
                    nd = d + (edge >> 15)
                    if nd < dist.get(v, INF):
                        dist[v] = nd
                        push(heap, (nd << 15) | v)
            for i in group:
                answers[i] = dist.get(plan_targets[i], -1)
    elif max_weight <= 64:
        # Dial's algorithm with a circular bucket array wider than the
        # largest edge weight: queued distances span at most max_weight,
        # so bucket index = distance & mask never aliases two live
        # distances.  If distances run far beyond the node count (a long
        # chain of heavy-but-small edges), bucket scanning would waste
        # time, so the search hands its queue over to a binary heap.
        nb = 1
        while nb <= max_weight:
            nb <<= 1
        mask = nb - 1
        scan_limit = 4 * n + 4096
        mark = bytearray(n)
        push = heappush
        pop = heappop
        for s, group in groups.items():
            wanted = {plan_targets[i] for i in group}
            for t in wanted:
                mark[t] = 1
            remaining = len(wanted)
            dist = [INF] * n
            dist[s] = 0
            buckets = [[] for _ in range(nb)]
            buckets[0].append(s)
            done = bytearray(n)
            cur = 0
            left = 1
            heap = None
            while left and remaining:
                bucket = buckets[cur & mask]
                while bucket:
                    u = bucket.pop()
                    left -= 1
                    if done[u] or dist[u] != cur:
                        continue
                    done[u] = 1
                    if mark[u]:
                        mark[u] = 0
                        remaining -= 1
                        if remaining == 0:
                            break
                    for edge in adj[u]:
                        v = edge & 32767
                        nd = cur + (edge >> 15)
                        if nd < dist[v]:
                            dist[v] = nd
                            buckets[nd & mask].append(v)
                            left += 1
                if not left or not remaining:
                    break
                cur += 1
                if cur > scan_limit:
                    heap = []
                    for queued in buckets:
                        for u in queued:
                            if not done[u]:
                                heap.append((dist[u] << 15) | u)
                    break
            if heap is not None and remaining:
                # Heap continuation after the Dial scan limit.  Entries
                # may be stale; the distance check filters them.
                heapify(heap)
                while heap:
                    h = pop(heap)
                    d = h >> 15
                    u = h & 32767
                    if d != dist[u] or done[u]:
                        continue
                    done[u] = 1
                    if mark[u]:
                        mark[u] = 0
                        remaining -= 1
                        if remaining == 0:
                            break
                    for edge in adj[u]:
                        v = edge & 32767
                        nd = d + (edge >> 15)
                        if nd < dist[v]:
                            dist[v] = nd
                            push(heap, (nd << 15) | v)
            if remaining:
                for t in wanted:
                    mark[t] = 0
            for i in group:
                d = dist[plan_targets[i]]
                answers[i] = d if d < INF else -1
    else:
        mark = bytearray(n)
        push = heappush
        pop = heappop
        for s, group in groups.items():
            wanted = {plan_targets[i] for i in group}
            for t in wanted:
                mark[t] = 1
            remaining = len(wanted)
            dist = [INF] * n
            dist[s] = 0
            heap = [s]
            while heap:
                h = pop(heap)
                d = h >> 15
                u = h & 32767
                if d != dist[u]:
                    continue
                if mark[u]:
                    mark[u] = 0
                    remaining -= 1
                    if remaining == 0:
                        break
                for edge in adj[u]:
                    v = edge & 32767
                    nd = d + (edge >> 15)
                    if nd < dist[v]:
                        dist[v] = nd
                        push(heap, (nd << 15) | v)
            if remaining:
                for t in wanted:
                    mark[t] = 0
            for i in group:
                d = dist[plan_targets[i]]
                answers[i] = d if d < INF else -1

    if pair_cache is not None:
        pair_cache = dict(zip(pairs, map(str, answers)))
        out = "\n".join([pair_cache[p] for p in zip(sources, targets)])
    else:
        out = "\n".join(map(str, answers))
    with open("/output/" + name[:-3] + ".out", "wb") as fh:
        fh.write(out.encode())


main()
