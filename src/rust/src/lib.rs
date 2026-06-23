// The 'roxido_registration' macro is called at the start of the 'lib.rs' file.
roxido_registration!();

use ordered_float::OrderedFloat;
use petgraph::Undirected;
use petgraph::stable_graph::{EdgeIndex, NodeIndex, StableGraph};
use petgraph::visit::{Bfs, EdgeRef};
use rand::distributions::WeightedIndex;
use rand::prelude::*;
use rand::seq::SliceRandom;
use rand_distr::WeightedAliasIndex;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashSet, VecDeque};
//use rand_distr::Normal;
use roxido::*;

enum NodeType {
    Observed,
    //Latent,
}

struct CCTree {
    tree: StableGraph<NodeType, (), Undirected>, // Edge weight is true if open, false if closed (masked)
    delta: ndarray::Array2<f64>,
    prop_dist: WeightedAliasIndex<f64>,
    inv_perm: Vec<usize>, // More stuff can be added later
    alpha: f64,
}

impl CCTree {
    fn new(delta: ndarray::Array2<f64>, alpha: f64) -> Self {
        let num_nodes = delta.nrows();
        let mut tree: StableGraph<NodeType, (), Undirected> =
            StableGraph::with_capacity(num_nodes, num_nodes);
        for _ in 0..num_nodes {
            tree.add_node(NodeType::Observed);
        }
        let mut obs_perm: Vec<usize> = (0..num_nodes).collect();
        let mut rng = rand::thread_rng();
        obs_perm.shuffle(&mut rng);
        for idx in 0..(num_nodes - 1) {
            tree.add_edge(
                NodeIndex::new(obs_perm[idx]),
                NodeIndex::new(obs_perm[idx + 1]),
                (),
            );
        }
        let prop_dist = build_sampler(&delta, alpha);
        Self {
            tree, // observed indices are fully chained, unobserved indices are entirely unattached
            delta,
            prop_dist,
            inv_perm: invert_permutation(&obs_perm),
            alpha,
        }
    }

    fn hamiltonian_update<R: rand::Rng + ?Sized>(
        &mut self,
        //dist: &WeightedAliasIndex<f64>,
        n_obs: usize,
        rng: &mut R,
    ) {
        let (i, j) = sample_pair(&self.prop_dist, rng);
        let a = NodeIndex::new(i);
        let b = NodeIndex::new(j);

        if self.tree.find_edge(a, b).is_some() {
            return;
        }

        let path = self.path_in_tree_contiguous(a, b, n_obs).unwrap();
        let delete_edge_position = rng.gen_range(1..path.len());
        let del1 = path[delete_edge_position - 1];
        let del2 = path[delete_edge_position];
        let del_edge = self.tree.find_edge(del1, del2).unwrap();
        self.tree.remove_edge(del_edge);
        self.tree.add_edge(a, b, ());
    }

    fn sample_unconnected_nodes(&self) -> Option<(NodeIndex, NodeIndex)> {
        // let node_count = self.tree.node_count();
        let node_count = self.tree.node_count();
        if node_count < 3 {
            return None;
        }

        let mut rng = rand::thread_rng();
        loop {
            /*
            let i = rng.gen_range(0..node_count);
            eprintln!("i: {}", i);
            let j = rng.gen_range(i + 1..node_count);
            */
            let i = rng.gen_range(0..(node_count - 1));
            let j = rng.gen_range(i + 1..node_count);

            let a = NodeIndex::new(i);
            let b = NodeIndex::new(j);

            if self.tree.find_edge(a, b).is_none() {
                return Some((a, b));
            }
        }
    }

    fn path_in_tree_contiguous(
        &self,
        a: NodeIndex,
        b: NodeIndex,
        n_obs: usize,
    ) -> Option<Vec<NodeIndex>> {
        let mut bfs = Bfs::new(&self.tree, a);
        let mut parent: Vec<Option<NodeIndex>> = vec![None; n_obs]; // Accounting for star node

        while let Some(u) = bfs.next(&self.tree) {
            //eprintln!("u: {}", u.index());
            if u == b {
                let mut path = vec![b];
                let mut cur = b;
                while let Some(p) = parent[cur.index()] {
                    path.push(p);
                    cur = p;
                }
                path.reverse();
                //eprintln!("path: {:?}", path);
                return Some(path);
            }

            for v in (&self.tree).neighbors(u) {
                //eprintln!("Neighbor of u ({}): {}", u.index(), v.index());
                if v != a && parent[v.index()].is_none() {
                    parent[v.index()] = Some(u);
                }
            }
        }
        None
    }

    fn close_and_cut(&mut self, a: NodeIndex, b: NodeIndex, n_obs: usize) {
        let cycle = self.path_in_tree_contiguous(a, b, n_obs).unwrap();
        //self.tree.add_edge(a, b, ());
        let cycle_len = cycle.len();

        let mut log_probs = vec![0.0; cycle_len];

        for idx in 0..(cycle_len - 1) {
            log_probs[idx] = self.delta[(cycle[idx].index(), cycle[idx + 1].index())];
        }
        log_probs[cycle_len - 1] = self.delta[(a.index(), b.index())];

        for val in &mut log_probs {
            *val *= self.alpha;
        }

        pseudonormalize_ln(&mut log_probs);

        // Note that log probs are not actually logged anymore
        let discrete_dist = WeightedIndex::new(&log_probs).unwrap();
        let mut rng = rand::thread_rng();
        let samp_index = discrete_dist.sample(&mut rng);
        if samp_index == cycle_len - 1 {
            return;
        } else {
            if let Some(cut_edge_index) = self
                .tree
                .find_edge(cycle[samp_index], cycle[samp_index + 1])
            {
                self.tree.remove_edge(cut_edge_index); // Cut
                self.tree.add_edge(a, b, ());
            }
        }
    }

    fn update_tree(&mut self, n_obs: usize) {
        let (a, b) = self.sample_unconnected_nodes().unwrap();
        self.close_and_cut(a, b, n_obs);
    }

    fn path_distance_from_node(&mut self, root: NodeIndex) -> Vec<f64> {
        let n_obs = self.tree.node_count();
        let mut ret = Vec::<f64>::with_capacity(n_obs);
        for node in self.tree.node_indices() {
            let path = self.path_in_tree_contiguous(root, node, n_obs).unwrap();
            let mut dist = 0.0;
            for path_node_idx in 1..path.len() {
                dist += self.delta[(path_node_idx - 1, path_node_idx)];
            }
            ret.push(dist);
        }
        ret
    }

    fn get_conn_comp(&mut self, num_to_cut: usize) -> Vec<Vec<NodeIndex>> {
        if num_to_cut == 0 {
            return vec![self.tree.node_indices().collect()];
        }

        let k = num_to_cut.min(self.tree.edge_count());

        let mut heap: BinaryHeap<Reverse<(OrderedFloat<f64>, EdgeIndex, NodeIndex, NodeIndex)>> =
            BinaryHeap::with_capacity(k + 1);

        for e in self.tree.edge_indices() {
            let (u, v) = self.tree.edge_endpoints(e).unwrap();
            let d = OrderedFloat(self.delta[(u.index(), v.index())]);

            if heap.len() < k {
                heap.push(Reverse((d, e, u, v)));
            } else if let Some(&Reverse((min_d, _, _, _))) = heap.peek() {
                if d > min_d {
                    heap.pop();
                    heap.push(Reverse((d, e, u, v)));
                }
            }
        }

        let mut removed = Vec::with_capacity(k);
        while let Some(Reverse((_d, e, u, v))) = heap.pop() {
            self.tree.remove_edge(e);
            removed.push((u, v));
        }

        let mut visited = HashSet::new();
        let mut components = Vec::new();

        for start in self.tree.node_indices() {
            if visited.contains(&start) {
                continue;
            }

            let mut q = VecDeque::new();
            let mut comp = Vec::new();

            visited.insert(start);
            q.push_back(start);

            while let Some(n) = q.pop_front() {
                comp.push(n);

                for nb in self.tree.neighbors(n) {
                    if visited.insert(nb) {
                        q.push_back(nb);
                    }
                }
            }

            components.push(comp);
        }

        for (u, v) in removed {
            self.tree.add_edge(u, v, ());
        }

        components
    }
}

fn sum_from_ln(ln_vals: &Vec<f64>) -> f64 {
    let max_val = ln_vals.iter().copied().reduce(f64::max).unwrap();
    let mut retval = 0.0;
    for x in ln_vals {
        retval += (*x - max_val).exp();
    }
    retval * max_val.exp()
}

fn pseudonormalize_ln(ln_vals: &mut Vec<f64>) {
    let max_val = ln_vals.iter().copied().reduce(f64::max).unwrap();
    for x in ln_vals {
        *x = (*x - max_val).exp();
    }
}

fn invert_permutation(p: &[usize]) -> Vec<usize> {
    let mut inv = vec![0; p.len()];
    for (i, &v) in p.iter().enumerate() {
        inv[v] = i;
    }
    inv
}

fn build_sampler(delta: &ndarray::Array2<f64>, alpha: f64) -> WeightedAliasIndex<f64> {
    let n = delta.nrows();
    let mut weights = Vec::with_capacity(n * (n - 1) / 2);

    for i in 1..n {
        for j in 0..i {
            weights.push((-alpha * delta[(i, j)]).exp());
        }
    }

    WeightedAliasIndex::new(weights).unwrap()
}

fn index_to_pair(k: usize) -> (usize, usize) {
    let kf = k as f64;
    let i = ((1.0 + (1.0 + 8.0 * kf).sqrt()) / 2.0).floor() as usize;
    let j = k - i * (i - 1) / 2;
    (i, j)
}

fn sample_pair<R: rand::Rng + ?Sized>(
    sampler: &WeightedAliasIndex<f64>,
    rng: &mut R,
) -> (usize, usize) {
    let k = sampler.sample(rng);
    index_to_pair(k)
}

#[roxido]
fn initialize_cctree(delta: &RMatrix, alpha: f64) {
    let n_obs = delta.nrow();
    let delta =
        ndarray::Array2::from_shape_vec((n_obs, n_obs), delta.to_f64(pc).slice().to_vec()).unwrap();
    let pt = CCTree::new(delta, alpha);
    RExternalPtr::encode(pt, "pt", pc)
}

#[roxido]
fn update_cctree(cctree_ptr: &mut RExternalPtr, n_iter: usize) {
    let ct: &mut CCTree = RExternalPtr::decode_mut::<CCTree>(cctree_ptr);
    let n_obs = ct.delta.nrows();
    for _ in 0..n_iter {
        ct.update_tree(n_obs);
    }
}

#[roxido]
fn hamiltonian_update_cctree(cctree_ptr: &mut RExternalPtr, n_iter: usize) {
    let ct: &mut CCTree = RExternalPtr::decode_mut::<CCTree>(cctree_ptr);
    let n_obs = ct.delta.nrows();
    //let dist = build_sampler(&ct.delta, ct.alpha);
    let mut rng = rand::thread_rng();
    for _ in 0..n_iter {
        ct.hamiltonian_update(n_obs, &mut rng);
    }
}

#[roxido]
fn get_connections(cctree_ptr: &mut RExternalPtr) {
    let ct: &mut CCTree = RExternalPtr::decode_mut::<CCTree>(cctree_ptr);
    let result = RMatrix::<i32>::from_value(0, ct.tree.edge_count(), 2, pc);

    for (row_idx, edge_idx) in ct.tree.edge_indices().enumerate() {
        let (start, end) = ct.tree.edge_endpoints(edge_idx).unwrap();
        result.set(row_idx, 0, start.index() as i32 + 1).stop();
        result.set(row_idx, 1, end.index() as i32 + 1).stop();
    }
    result
}

#[roxido]
fn get_distances(cctree_ptr: &mut RExternalPtr) {
    let ct: &mut CCTree = RExternalPtr::decode_mut::<CCTree>(cctree_ptr);
    let result = RVector::<f64>::from_value(0.0, ct.tree.edge_count(), pc);
    for (row_idx, edge_idx) in ct.tree.edge_indices().enumerate() {
        let (start, end) = ct.tree.edge_endpoints(edge_idx).unwrap();
        result
            .set(row_idx, ct.delta[(start.index(), end.index())])
            .stop();
    }
    result
}

#[roxido]
fn set_alpha(cctree_ptr: &mut RExternalPtr, new_alpha: f64) {
    let ct: &mut CCTree = RExternalPtr::decode_mut::<CCTree>(cctree_ptr);
    ct.alpha = new_alpha;
    ct.prop_dist = build_sampler(&ct.delta, new_alpha);
}

#[roxido]
fn get_path_distances_from_node(cctree_ptr: &mut RExternalPtr, node_index: usize) {
    let ct: &mut CCTree = RExternalPtr::decode_mut::<CCTree>(cctree_ptr);
    let dists = ct.path_distance_from_node(NodeIndex::new(node_index));
    let result = RVector::<f64>::from_value(0.0, ct.tree.edge_count(), pc);
    for obs_idx in 0..ct.tree.edge_count() {
        result.set(obs_idx, dists[obs_idx]).stop();
    }
    result
}

#[roxido]
fn lpost(cctree_ptr: &mut RExternalPtr) {
    let mut result = 0.0;
    let ct: &mut CCTree = RExternalPtr::decode_mut::<CCTree>(cctree_ptr);
    for edge_idx in ct.tree.edge_indices() {
        let (start, end) = ct.tree.edge_endpoints(edge_idx).unwrap();
        result -= ct.delta[(start.index(), end.index())];
    }
    ct.alpha * result
}

#[roxido]
fn get_conn_comp(cctree_ptr: &mut RExternalPtr, num_to_cut: usize) {
    let ct: &mut CCTree = RExternalPtr::decode_mut::<CCTree>(cctree_ptr);
    let comps = ct.get_conn_comp(num_to_cut);
    let result = RVector::<i32>::from_value(0, ct.tree.node_count(), pc);
    for comp_idx in 0..(num_to_cut + 1) {
        for node_idx in 0..comps[comp_idx].len() {
            result
                .set(comps[comp_idx][node_idx].index(), comp_idx as i32 + 1)
                .stop(); // Adjusting for indexing
        }
    }
    result
}

// This shows how to create R objects from Rust types using the 'to_r' method.
#[roxido]
fn create_r_objects_from_rust_types() {
    // Scalars
    let _x = 0.0.to_r(pc);
    let _x = 0.to_r(pc);
    let _x = 0_u8.to_r(pc);
    let _x = false.to_r(pc);
    let _x = "A".to_r(pc);
    let _x = (String::from("A")).to_r(pc);
    // Arrays to be used later
    let array_f64 = [0.0, 1.0];
    let array_i32 = [0, 1];
    let array_u8 = [0_u8, 1];
    let array_bool = [false, true];
    let array_str = ["A", "B"];
    // Array
    let _x = array_f64.to_r(pc);
    let _x = array_i32.to_r(pc);
    let _x = array_u8.to_r(pc);
    let _x = array_bool.to_r(pc);
    let _x = array_str.to_r(pc);
    // Reference to array
    let _x = (&array_f64).to_r(pc);
    let _x = (&array_i32).to_r(pc);
    let _x = (&array_u8).to_r(pc);
    let _x = (&array_bool).to_r(pc);
    let _x = (&array_str).to_r(pc);
    // (Reference to a) Slice
    let _x = (&array_f64[..]).to_r(pc);
    let _x = (&array_i32[..]).to_r(pc);
    let _x = (&array_u8[..]).to_r(pc);
    let _x = (&array_bool[..]).to_r(pc);
    let _x = (&array_str[..]).to_r(pc);
    // Iterator
    let _x = array_f64.iter().to_r(pc);
    let _x = array_i32.iter().to_r(pc);
    let _x = array_u8.iter().to_r(pc);
    let _x = array_bool.iter().to_r(pc);
    // IntoIterator
    let _x = array_f64.into_iter().to_r(pc);
    let _x = array_i32.into_iter().to_r(pc);
    let _x = array_u8.into_iter().to_r(pc);
    let _x = array_bool.into_iter().to_r(pc);
    // Map from iterator
    let _x = array_f64.iter().map(|x| 2.0 * x).to_r(pc);
    let _x = array_i32.iter().map(|x| 2 * x).to_r(pc);
    let _x = array_u8.iter().map(|x| 2 * x).to_r(pc);
    let _x = array_bool.iter().map(|x| !x).to_r(pc);
    // Map from into_iterator
    let _x = array_f64.into_iter().map(|x| 2.0 * x).to_r(pc);
    let _x = array_i32.into_iter().map(|x| 2 * x).to_r(pc);
    let _x = array_u8.into_iter().map(|x| 2 * x).to_r(pc);
    let _x = array_bool.into_iter().map(|x| !x).to_r(pc);
    // Unit type
    let _x = ().to_r(pc);
    // SEXP
    let _x = R::null().sexp().to_r(pc);
    // T: RObjectVariant
    let _x = 0_i32.to_r(pc).to_r(pc);
}

/*
fn collect_dangling_node_vals(
    &self,
    start: NodeIndex,
    back_path: EdgeIndex,
    forward_path: EdgeIndex,
) -> (usize, f64) {
    let n = self.tree.node_count();
    let mut visited = vec![false; n];
    let mut stack = Vec::<NodeIndex>::with_capacity(n);
    let mut n_dangling: usize = 0;
    let mut sum_s_dangling: f64 = 0.0;

    visited[start.index()] = true;
    stack.push(start);

    while let Some(u) = stack.pop() {
        n_dangling += 1;
        sum_s_dangling += self.residuals[u.index() - 1]; // Accounting for the star node

        for e in self.tree.edges(u) {
            if e.id() == back_path || e.id() == forward_path {
                continue;
            }

            let v = e.target();
            let vi = v.index();

            if !visited[vi] {
                visited[vi] = true;
                stack.push(v);
            }
        }
    }

    (n_dangling, sum_s_dangling)
}



// The star node should be deleted before this function is called
    fn connected_components(&mut self, n_obs: usize) -> (Vec<usize>, Vec<usize>, usize) {
        let mut comp = vec![usize::MAX; n_obs];
        let mut sizes = Vec::new();
        let mut stack = Vec::with_capacity(n_obs);
        let mut cid = 0;

        /*
        eprintln!(
            "Number of nodes we're dealing with: {}",
            self.tree.node_count()
        );
        */

        // for start in self.tree.node_indices() {
        for obs_idx in 0..n_obs {
            let start = NodeIndex::new(obs_idx);
            let s = start.index();
            if comp[s] != usize::MAX {
                continue;
            }

            // Otherwise, start a new component
            let mut size = 0;
            comp[s] = cid;
            stack.push(start);

            while let Some(u) = stack.pop() {
                size += 1;
                for v in self.tree.neighbors(u) {
                    let vi = v.index();
                    if comp[vi] == usize::MAX {
                        comp[vi] = cid;
                        stack.push(v);
                    }
                }
            }

            sizes.push(size);
            cid += 1;
        }

        (comp, sizes, cid)
    }


fn close_and_cut(
        &mut self,
        a: NodeIndex,
        b: NodeIndex,
        n_obs: usize,
        alpha: &nalgebra::DMatrix<f64>,
    ) {
        let mut cycle = self.path_in_tree_contiguous(a, b, n_obs).unwrap();
        self.tree.add_edge(a, b, ());
        let cycle_len = cycle.len();
        let mut n_dangling = vec![0; cycle_len];
        //let mut sum_s_dangling = vec![0.0; cycle_len];

        for idx in 1..(cycle_len - 1) {
            let back_path = self.tree.find_edge(cycle[idx - 1], cycle[idx]).unwrap();
            let forward_path = self.tree.find_edge(cycle[idx], cycle[idx + 1]).unwrap();
            (n_dangling[idx], sum_s_dangling[idx]) =
                self.collect_dangling_node_vals(cycle[idx], back_path, forward_path);
        }
        let back_path = self
            .tree
            .find_edge(cycle[cycle_len - 2], cycle[cycle_len - 1])
            .unwrap();
        let forward_path = self.tree.find_edge(cycle[cycle_len - 1], cycle[0]).unwrap();
        (n_dangling[cycle_len - 1], sum_s_dangling[cycle_len - 1]) =
            self.collect_dangling_node_vals(cycle[cycle_len - 1], back_path, forward_path);

        for idx in 1..cycle_len {
            n_dangling[idx] += n_dangling[idx - 1];
            sum_s_dangling[idx] += sum_s_dangling[idx - 1];
        } // Now it's cumulative

        let mut log_probs = vec![0.0; cycle_len];
        let lambda: f64 = 1.0;
        let tau: f64 = 1.0;
        let alpha_connectivity_param: f64 = 3.0; // Certainly not a well-informed choice

        // Handling the first probability, where the back path goes to the star node
        // and access to alpha is contraindicated
        let remaining_n = n_dangling[cycle_len - 1] as f64;
        let remaining_s = sum_s_dangling[cycle_len - 1];
        log_probs[0] = -0.5 * (tau).ln() - 0.5 * (tau + lambda * remaining_n).ln()
            + lambda / (2.0 * (tau + lambda * remaining_n)) * remaining_s * remaining_s
            - alpha_connectivity_param;
        // Main loop
        for idx in 1..(cycle_len - 1) {
            /*
            eprintln!(
                "cycle[idx].index() - 1: {}, cycle[idx + 1].index() - 1: {}",
                cycle[idx].index() - 1,
                cycle[idx + 1].index() - 1
            );
            */
            let accum_n = n_dangling[idx] as f64;
            let accum_s = sum_s_dangling[idx];
            let remaining_n = (n_dangling[cycle_len - 1] - n_dangling[idx]) as f64;
            let remaining_s = sum_s_dangling[cycle_len - 1] - sum_s_dangling[idx];
            log_probs[idx] = -0.5 * (tau + lambda * accum_n).ln()
                - 0.5 * (tau + lambda * remaining_n).ln()
                + lambda / (2.0 * (tau + lambda * accum_n)) // Consider mul_add
                    * accum_s * accum_s
                + lambda / (2.0 * (tau + lambda * remaining_n)) * remaining_s * remaining_s
                - alpha[(cycle[idx].index() - 1, cycle[idx + 1].index() - 1)];
        }
        // Handling the last probability
        log_probs[cycle_len - 1] = log_probs[0];

        let max_log_prob = log_probs
            .iter()
            .copied()
            .max_by(|a, b| a.partial_cmp(b).unwrap())
            .unwrap();
        log_probs.iter_mut().for_each(|x| *x -= max_log_prob);
        log_probs.iter_mut().for_each(|x| *x = x.exp());

        // Note that log probs are not actually logged anymore
        let discrete_dist = WeightedIndex::new(&log_probs).unwrap();
        let mut rng = rand::thread_rng();
        let samp_index = discrete_dist.sample(&mut rng);
        if samp_index == cycle_len - 1 {
            let cut_edge_index = self.tree.find_edge(cycle[cycle_len - 1], cycle[0]).unwrap();
            self.tree.remove_edge(cut_edge_index);
        } else {
            if let Some(cut_edge_index) = self
                .tree
                .find_edge(cycle[samp_index], cycle[samp_index + 1])
            {
                self.tree.remove_edge(cut_edge_index); // Cut
            }
        }
    }


                */
