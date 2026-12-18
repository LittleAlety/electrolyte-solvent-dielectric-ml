"""UER030: data-lineage graph with upstream-invalidation propagation.

Builds a DAG from the asset registry's DATA_LINEAGE table and answers:
* topological order;
* descendants of an asset (all transitive children);
* which assets are stale: a node whose own content hash no longer matches the
  registry, or any node with a stale ancestor (invalidation propagates).
"""
from __future__ import annotations

from collections import defaultdict, deque
from pathlib import Path


class LineageGraph:
    def __init__(self, lineage_rows: list[dict], asset_ids: set[str] | None = None):
        self.parent: dict[str, list[str]] = defaultdict(list)   # child -> parents
        self.children: dict[str, list[str]] = defaultdict(list)  # parent -> children
        self.nodes: set[str] = set(asset_ids) if asset_ids else set()
        for row in lineage_rows:
            child = row.get("asset_id") or row.get("child_asset_id")
            parent = row.get("parent_asset_id") or row.get("parent_asset")
            if not child or not parent:
                continue
            self.parent[child].append(parent)
            self.children[parent].append(child)
            self.nodes.add(child)
            self.nodes.add(parent)

    def topo_order(self) -> list[str]:
        indeg = {n: len(self.parent.get(n, [])) for n in self.nodes}
        q = deque(sorted(n for n, d in indeg.items() if d == 0))
        out = []
        while q:
            n = q.popleft()
            out.append(n)
            for c in sorted(self.children.get(n, [])):
                indeg[c] -= 1
                if indeg[c] == 0:
                    q.append(c)
        if len(out) != len(self.nodes):
            raise ValueError("lineage graph contains a cycle")
        return out

    def descendants(self, asset_id: str) -> set[str]:
        seen = set()
        stack = list(self.children.get(asset_id, []))
        while stack:
            n = stack.pop()
            if n in seen:
                continue
            seen.add(n)
            stack.extend(self.children.get(n, []))
        return seen

    def ancestors(self, asset_id: str) -> set[str]:
        seen = set()
        stack = list(self.parent.get(asset_id, []))
        while stack:
            n = stack.pop()
            if n in seen:
                continue
            seen.add(n)
            stack.extend(self.parent.get(n, []))
        return seen

    def stale(self, dirty: set[str]) -> set[str]:
        """All assets invalidated by ``dirty`` (itself + every descendant)."""
        out = set(dirty)
        for d in dirty:
            out |= self.descendants(d)
        return out

    def orphans(self) -> list[str]:
        return sorted(n for n in self.nodes
                      if n not in self.parent and n not in self.children)
