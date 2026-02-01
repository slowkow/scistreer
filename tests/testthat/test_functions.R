library(scistreer)
library(tidygraph)

test_that("Small input works", {
    tree = run_scistree(P_small, verbose = F)
    expect_equal(round(tree$likelihood, 3), -1606.497)
})

test_that("Score tree works", {
    l = score_tree(tree_small, P_small)$l_tree
    expect_equal(round(l, 3), -1606.497)
})

test_that("Score tree C++ works", {
    tree_small = reorder(tree_small, order = 'postorder')
    l = score_tree_cpp(tree_small$edge, P_small)
    expect_equal(round(l, 3), -1606.497)
})

test_that("annotate_tree and mut_to_tree work correctly", {
    gtree = annotate_tree(tree_small, P_small)
    node_df = gtree %>% activate(nodes) %>% as.data.frame()
    edge_df = gtree %>% activate(edges) %>% as.data.frame()
    
    # Check that GT and last_mut columns exist
    expect_true("GT" %in% colnames(node_df))
    expect_true("last_mut" %in% colnames(node_df))
    
    # Build a parent map
    parent_map = setNames(edge_df$from, edge_df$to)
    
    # Verify GT accumulates correctly: GT at node = parent GT + site (if has site)
    for (i in 1:nrow(node_df)) {
        node_id = node_df$id[i]
        node_gt = node_df$GT[i]
        node_site = node_df$site[i]
        
        if (as.character(node_id) %in% names(parent_map)) {
            parent_id = parent_map[[as.character(node_id)]]
            parent_gt = node_df$GT[node_df$id == parent_id]
            
            if (is.na(node_site) || node_site == "") {
                expected_gt = parent_gt
            } else if (parent_gt == "") {
                expected_gt = node_site
            } else {
                expected_gt = paste(parent_gt, node_site, sep = ",")
            }
            
            expect_equal(node_gt, expected_gt, 
                         info = paste("GT mismatch at node", node_id))
        }
    }
    
    # Verify last_mut: if node has site, last_mut = site; else inherited from parent
    for (i in 1:nrow(node_df)) {
        node_id = node_df$id[i]
        node_site = node_df$site[i]
        node_last_mut = node_df$last_mut[i]
        
        if (!is.na(node_site) && node_site != "") {
            expect_equal(node_last_mut, node_site,
                         info = paste("last_mut mismatch at node", node_id))
        } else if (as.character(node_id) %in% names(parent_map)) {
            parent_id = parent_map[[as.character(node_id)]]
            parent_last_mut = node_df$last_mut[node_df$id == parent_id]
            expect_equal(node_last_mut, parent_last_mut,
                         info = paste("last_mut inheritance mismatch at node", node_id))
        }
    }
})

# test_that("Conversion between phylo and tree graph works", {
#     tree_small_new = to_phylo(annotate_tree(tree_small, P_small))
#     l0 = score_tree(to_phylo(gtree_small), P_small)$l_tree
#     l1 = score_tree(tree_small, P_small)$l_tree
# })