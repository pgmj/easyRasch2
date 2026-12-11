# RMdifTree: notes for later development

## Idea: pass a tree result and two nodes to the follow-up functions (2026-12-11)

Not decided, not implemented. Recorded for later.

Following up a tree split currently takes several base-R steps (see the DIF vignette,
"From a tree to anchored tests"):

```r
tree_res <- RMdifTree(sim_items, covariates = covs, output = "list")
memb <- tree_res$membership
young_mid <- ifelse(memb$Rule %in% c("age <= 30", "30 < age <= 55"),
                    memb$Rule, NA)
RMdifAnchor(sim_items, dif_var = young_mid, reference = "30 < age <= 55")
```

Idea: `RMdifAnchor()` and `RMdifImpact()` accept the `RMdifTree()` list result as `dif_var`
plus the two terminal nodes to compare, for example
`RMdifAnchor(sim_items, dif_var = tree_res, nodes = c(2, 4))`.

Motivation: the package goal is that functions need little general R knowledge.

Decision 2026-12-11: keep the explicit node labelling in the vignette for now, because it shows
which respondents are compared. Revisit as part of later RMdifTree development.

Open design questions if revisited:

- Nodes by `NodeID` (as in the plot) or by rule label, or both?
- Which node is the reference by default?
- Should the result caption name the rules rather than the node numbers?
- Check that `data` and the tree's rows match (same `n`, same row order), and error if not.
