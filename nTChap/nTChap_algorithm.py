import os
import random
import sortedcontainers
from itertools import combinations
import multiprocessing
from collections import defaultdict
import time
import sys
import shutil
import networkx as nx

from .community_detection import find_communities

# calculate similarity between reads
def get_similarity(common_pos, consensusA, consensusB, min_ovl, min_sim, min_overlap, min_ovl_len):
    # common_pos = self.positions & other.positions
    if len(consensusA) < len(consensusB):
        setA = consensusA
        setB = consensusB
    else:
        setA = consensusB
        setB = consensusA
    if len(common_pos)/len(setA) >= min_ovl and len(common_pos) >= min_ovl_len or len(common_pos) >= min_overlap:
        common_set = setA & setB
        local_similarity = len(common_set)/len(common_pos)
        if local_similarity < min_sim:
            local_similarity = 0
    else:
        local_similarity = 0

    return local_similarity


def identify_merged_cluster_id(common_pos, cluster_idA, cluster_idB):
    merged_id = {}
    for pos in common_pos:
        baseA = cluster_idA[pos]
        baseB = cluster_idB[pos]
        base_possibilities = set().union(baseA["bases"].keys(), baseB["bases"].keys())
        base_new = {"bases": {}, "total": baseA["total"] + baseB["total"]}
        for base in base_possibilities:
            if base_new["total"] > 0:
                base_new["bases"][base] = (baseA["bases"].get(base,0)*baseA["total"] + baseB["bases"].get(base,0)*baseB["total"])/base_new["total"]
            else:
                base_new["bases"][base] = 0
        merged_id[pos] = base_new
    for pos in cluster_idA.keys():
        if pos not in common_pos:
            merged_id[pos] = cluster_idA[pos]
    for pos in cluster_idB.keys():
        if pos not in common_pos:
            merged_id[pos] = cluster_idB[pos]

    return merged_id

def identity_change_bool(merged_id, clustering_id, common_pos, max_ID):
    overall_change = 0
    n_all_seq = 0
    if len(common_pos) == 0:
        return True
    for pos in common_pos:
        demographics = clustering_id[pos]
        best_base = max(demographics["bases"].values())
        n_all_seq += merged_id[pos]["total"]
        for base, proportion in demographics["bases"].items():
            if proportion == best_base:
                if merged_id[pos]["bases"][base] - proportion < 0:
                    overall_change += abs(merged_id[pos]["bases"][base] - proportion)*merged_id[pos]["total"]
            else:
                if merged_id[pos]["bases"][base] - proportion > 0:
                    overall_change += abs(proportion - merged_id[pos]["bases"][base])*merged_id[pos]["total"]
    if n_all_seq == 0:
        return True
    if overall_change/n_all_seq > max_ID:
        return True
    else:
        return False


def identity_thef_bool(clusterA, clusterB, max_ID):
    common_pos = clusterA["positions"] & clusterB["positions"]
    cluster_idA = clusterA["cluster_id"]
    cluster_idB = clusterB["cluster_id"]
    merged_id = identify_merged_cluster_id(common_pos, cluster_idA, cluster_idB)
    if identity_change_bool(merged_id, cluster_idA, common_pos, max_ID) and identity_change_bool(merged_id, cluster_idB, common_pos, max_ID):
        return True
    else:
        return False


def find_pairs(clusters_info,similarity_index, min_sim, max_ID, banned_cluster_names):
    index = 0
    indexes = []
    best_pairs = []
    for comb in reversed(similarity_index):
        index -= 1
        nameA = comb[2]
        nameB = comb[3]
        if nameA in banned_cluster_names or nameB in banned_cluster_names:
            indexes.append(index)
            continue
        similarity = comb[0]
        if similarity >= min_sim:
            clusterA = clusters_info[nameA]
            clusterB = clusters_info[nameB]
            if not identity_thef_bool(clusterA, clusterB, max_ID):
                best_pairs.append([nameA, nameB])
                return best_pairs, indexes
            else:
                indexes.append(index)
    return best_pairs, indexes


def consensus(cluster_id):
    consensus = set()
    for pos in cluster_id.keys():
        highest_pct = max(cluster_id[pos]["bases"].values())
        for base, percentage in cluster_id[pos]["bases"].items():
            if percentage == highest_pct:
                consensus.add(pos + "=" + base)
                break
    return frozenset(consensus)


def merged_sub_cluster(check_list):
    similarity_list = check_list[0][0]
    IG = check_list[0][1]
    clusters_info = check_list[1]
    min_ovl = check_list[2]
    min_sim = check_list[3]
    max_ID = check_list[4]
    min_overlap = check_list[5]
    min_ovl_len = check_list[6]

    banned_cluster_names = set()

    similarity_index = sortedcontainers.SortedList()
    similarity_index.update(similarity_list)
    pairs, indexes = find_pairs(clusters_info, similarity_index, min_sim, max_ID, banned_cluster_names)
    i = 0
    while pairs != []:
        for index in reversed(indexes):
            similarity_index.pop(index)
        for pair in pairs:
            banned_cluster_names.update(pair)
            first = pair[0]
            second = pair[1]
            new_name = first.split("#")[0] + "#" + str(i)
            new_reads_name = clusters_info[first]["reads_name"] | clusters_info[second]["reads_name"]
            common_positions = clusters_info[first]["positions"] & clusters_info[second]["positions"]
            cluster_id_1 = clusters_info[first]["cluster_id"]
            cluster_id_2 = clusters_info[second]["cluster_id"]
            new_cluster_id = identify_merged_cluster_id(common_positions, cluster_id_1, cluster_id_2)
            new_consensus = consensus(new_cluster_id)
            new_positions = set([var.split("=")[0] for var in new_consensus])
            del clusters_info[first]
            del clusters_info[second]
            clusters_info[new_name] = {"reads_name": new_reads_name, "positions": new_positions, "cluster_id": new_cluster_id, "consensus": new_consensus, "similarities": dict()}
            neighbors = set(IG.neighbors(first)) | set(IG.neighbors(second))
            neighbors.remove(first)
            neighbors.remove(second)
            IG.remove_node(first)
            IG.remove_node(second)
            for neighbor in neighbors:
                clusterB = clusters_info[neighbor]
                new_common_pos = new_positions & clusterB["positions"]
                if len(new_common_pos) >= min_ovl_len:
                    similarity = get_similarity(new_common_pos, new_consensus, clusterB["consensus"], min_ovl, min_sim, min_overlap, min_ovl_len)
                    if similarity >= min_sim:
                        IG.add_edge(neighbor,new_name,weight=similarity)
                        similarity_index.add([similarity, len(new_common_pos), new_name, neighbor])
            i += 1
        pairs, indexes = find_pairs(clusters_info, similarity_index, min_sim, max_ID, banned_cluster_names)

    for cid in IG.nodes():
        tmp = clusters_info[cid]
        tmp["similarities"] = IG[cid]

        clusters_info[cid] = tmp

    return len(IG)


def check_clusters(cid_vertices, G, clusters_info, min_ovl, min_sim, max_ID, min_overlap, min_ovl_len):
    check_input = dict()
    number_clusters = 0
    for cid, vertices in cid_vertices.items():
        if len(vertices) == 1:
            number_clusters += 1
        else:
            tmp_IG = nx.induced_subgraph(G,vertices)
            IG = tmp_IG.copy()
            tmp_IG = ""
            similarity_index = list()
            for edge in IG.edges:
                verA = edge[0]
                verB = edge[1]
                if verA == verB:
                    continue
                similarity = IG[verB][verA]['weight']
                common_pos = clusters_info[verA]["positions"] & clusters_info[verB]["positions"]
                similarity_index.append([similarity, len(common_pos), verA, verB])
            if len(similarity_index) == 0:
                number_clusters += len(vertices)
            else:
                check_input[cid] = [similarity_index, IG]

    for cid in check_input.keys():
        list_v = [check_input[cid], clusters_info, min_ovl, min_sim, max_ID, min_overlap, min_ovl_len]
        n = merged_sub_cluster(list_v)
        number_clusters += n

    return number_clusters


def contract_clusters(clusters_info, min_ovl, min_sim, min_overlap, min_ovl_len):
    new_G = nx.Graph()
    for comb in combinations(clusters_info.keys(), 2):
        cidA = comb[0]
        cidB = comb[1]
        tmpA = clusters_info[cidA]
        tmpB = clusters_info[cidB]
        if cidA in clusters_info[cidB]["similarities"]:
            similarity = clusters_info[cidB]["similarities"][cidA]['weight']
            if similarity >= min_sim:
                new_G.add_edge(cidA, cidB, weight=similarity)
        else:
            common_pos = tmpA["positions"] & tmpB["positions"]
            if len(common_pos) >= min_ovl_len:
                similarity = get_similarity(common_pos, tmpA["consensus"], tmpB["consensus"], min_ovl, min_sim, min_overlap, min_ovl_len)
                if similarity >= min_sim:
                    new_G.add_edge(cidA, cidB, weight=similarity)

    return new_G


# initialize G and cluster_info
def initializeG(queue, out_queue, min_ovl, min_sim, min_overlap, min_ovl_len):
    local_infos = dict()
    while True:
        combination_batch = queue.get()
        if combination_batch == "end":
            out_queue.put(local_infos)
            return None
        for comb in combination_batch:
            v_i = comb[0]
            v_j = comb[1]
            cluster_i = clusters_infos[v_i]
            cluster_j = clusters_infos[v_j]
            local_infos.setdefault(v_i, {})
            local_infos.setdefault(v_j, {})
            common_positions = cluster_i["positions"] & cluster_j["positions"]
            if len(common_positions) >= min_ovl_len:
                similarity = get_similarity(common_positions, cluster_i["consensus"], cluster_j["consensus"], min_ovl, min_sim, min_overlap, min_ovl_len)
                if similarity == 0:
                    continue
                local_infos[v_i][v_j] = similarity
                local_infos[v_j][v_i] = similarity


def start_initializeG(queue, out_queue, clusters_infos_queue, clusters_infos, min_ovl, min_sim, min_overlap, min_ovl_len, thread_number):
    all_process = list()
    for thread in range(0, thread_number-1):
        initializeG_p = multiprocessing.Process(target=initializeG, args=((queue),(out_queue),(min_ovl),(min_sim),(min_overlap),(min_ovl_len)))
        initializeG_p.daemon = True
        initializeG_p.start()
        all_process.append(initializeG_p)
    initialize_merge_p = multiprocessing.Process(target=initialize_merge, args=((out_queue),(clusters_infos_queue),(clusters_infos),))
    initialize_merge_p.daemon = True
    initialize_merge_p.start()
    all_process.append(initialize_merge_p)

    return all_process


def initialize_merge(out_queue, clusters_infos_queue, clusters_infos):
    while True:
        local_dict = out_queue.get()
        if local_dict == "end":
            clusters_infos_queue.put(clusters_infos)
            return None
        for nameA in local_dict.keys():
            for nameB, similarity in local_dict[nameA].items():
                clusters_infos[nameA]["similarities"][nameB] = {'weight':similarity}


def compute_reads_similarity(reduced_reads, min_ovl, min_sim, min_overlap, min_ovl_len, thread_number):
    global clusters_infos
    clusters_infos = dict()
    for read_name, var_seq in reduced_reads.items():
        reads_name = set()
        reads_name.add(read_name)
        positions = set([var.split("=")[0] for var in var_seq])
        cluster_id = dict()
        for var in var_seq:
            var = var.split("=")
            cluster_id.setdefault(var[0], {"bases": {var[1]: 1.0}, "total": 1})
        clusters_infos[read_name] = {"reads_name": reads_name, "positions": positions, "cluster_id": cluster_id, "consensus": var_seq, "similarities": dict()}

    print("compute similarity between reduced reads")
    batch_size = 50000

    #Create a queue for all the combinations
    combination_queue = multiprocessing.Queue(maxsize=3*thread_number)
    local_similarity_dict_queue = multiprocessing.Queue()
    clusters_infos_queue = multiprocessing.Queue()

    # Start the cache filling processes up before filling up the queue
    all_process = start_initializeG(combination_queue, local_similarity_dict_queue, clusters_infos_queue, clusters_infos, min_ovl, min_sim, min_overlap, min_ovl_len, thread_number)
    all_initG = all_process[0:-1]
    init_merge = all_process[-1]

    # Fill up the queue with combinations
    current_batch = []
    i = 0
    for comb in combinations(clusters_infos.keys(), 2):
        current_batch.append(comb)
        if len(current_batch) > batch_size:
            combination_queue.put(current_batch)
            i += 1
            current_batch = []
    #  Ensure that when current_batch is less than 50000, it can still be successfully added.
    if len(current_batch) > 0:
        combination_queue.put(current_batch)
        current_batch=[]

    # Fill the queue with end signals
    for thread in range(0, thread_number):
        combination_queue.put("end")

    for initG_p in all_initG:
        initG_p.join()

    local_similarity_dict_queue.put("end")

    clusters_infos = clusters_infos_queue.get()

    init_merge.join()

    manager = multiprocessing.Manager()
    clusters_info = manager.dict()

    G = nx.Graph()
    for cidA, cluster in clusters_infos.items():
        clusters_info[cidA] = cluster
        for cidB, similarity in cluster["similarities"].items():
            G.add_edge(cidA, cidB, weight=similarity['weight'])
    del clusters_infos

    return G, clusters_info


def create_reverse_dict(dictionary):
    reverse_dict = {}
    for key, val in dictionary.items():
        reverse_dict[val] = key
    return reverse_dict


def create_directory(path):
    if os.path.exists(path):
        shutil.rmtree(path)
    os.makedirs(path)

def write_final_phased_output_to_files(phased_snps_file, phased_read_name_file, clusters_info, min_len,ctg_name):
    phasedSNP_text = ""
    clustered_read_name_text = ""
    i = 0
    for cid, cluster_info in clusters_info.items():
        if len(clusters_info[cid]["reads_name"]) <= min_len:
            continue
        if len(clusters_info[cid]["reads_name"]) > 1:
            i += 1
        for snp in cluster_info["consensus"]:
            pos = snp.split("=")[0]
            base = snp.split("=")[1]
            phasedSNP_text += "\t".join([cid, ctg_name, pos, base]) + "\n"
        for read_name in cluster_info["reads_name"]:
            clustered_read_name_text += "\t".join([cid, read_name]) + "\n"
    print(i)
    with open(phased_snps_file, "a") as f:
        f.write(phasedSNP_text)

    with open(phased_read_name_file, "a") as f:
        f.write(clustered_read_name_text)

def phasing_contig(reduced_reads, ctg_name, phased_snps_file, phased_read_name_file, thread_number, out_dir, max_ID, min_len, min_ovl, min_sim, min_overlap, min_ovl_len):
    print("compute G")
    G, clusters_info_init = compute_reads_similarity(reduced_reads, min_ovl, min_sim, min_overlap, min_ovl_len, thread_number)

    manager = multiprocessing.Manager()
    clusters_info = manager.dict()
    init_c = G.nodes
    for read_name in init_c:
        clusters_info[read_name] = clusters_info_init[read_name]
    clusters_info_init = ""

    iter_time = 0
    while True:
        iter_time += 1
        print("iteration times: ", iter_time)
        len_cid_vertices = len(G)

        map_id = {vid:i for i,vid in enumerate(G.nodes)}
        rev_map_id = create_reverse_dict(map_id)
        G = nx.relabel_nodes(G, map_id)
        partition = find_communities(G)

        # partition node:cid
        cid_vertices = {}
        for vid, cid in partition.items():
            cid_vertices.setdefault(str(cid),set())
            cid_vertices[str(cid)].add(rev_map_id[vid])

        G = nx.relabel_nodes(G, rev_map_id)

        if len_cid_vertices == len(cid_vertices):
            break

        len_checked_cid_vertices = check_clusters(cid_vertices, G, clusters_info, min_ovl, min_sim, max_ID, min_overlap, min_ovl_len)

        if len_cid_vertices == len_checked_cid_vertices:
            break

        G = contract_clusters(clusters_info, min_ovl, min_sim, min_overlap, min_ovl_len)

    len_G  = len(G)
    len_clusters_info = len(clusters_info)
    print("lengths of G and clusters_info", len_G, len_clusters_info)

    write_final_phased_output_to_files(phased_snps_file, phased_read_name_file, clusters_info, min_len,ctg_name)

    return ctg_name+" phasing completed!"

def phasing(reduced_reads_file, thread_number, out_dir, out_name, max_ID, min_len, min_ovl, min_sim, min_overlap, min_ovl_len):
    thread_number = int(thread_number)
    max_ID = float(max_ID)
    min_ovl = float(min_ovl)
    min_sim = float(min_sim)
    min_overlap = int(min_overlap)
    min_ovl_len = int(min_ovl_len)
    min_len = int(min_len)
    outdir_name = "phased_"+out_name

    # load reduced reads
    reads_dict = dict()
    with open(reduced_reads_file, "r") as f:
        for line in f:
            if line[0] == ">":
                line=line.strip()
                ctg_name = line[1:]
                reads_dict[ctg_name] = dict()
            else:
                line = line.strip("\n").split("\t")
                reads_dict[ctg_name][line[0]] = frozenset(line[1:])

    phased_path = os.path.join(out_dir, "Phased")
    phased_snps_file = os.path.join(phased_path, outdir_name+"_variants.tsv")
    phased_read_name_file = os.path.join(phased_path, outdir_name+"_clustered_read_name.tsv")
    if os.path.exists(phased_snps_file):
        os.remove(phased_snps_file)
    if os.path.exists(phased_read_name_file):
        os.remove(phased_read_name_file)

    for ctg_name, reduced_reads in reads_dict.items():
        phasing_contig(reduced_reads, ctg_name, phased_snps_file, phased_read_name_file, thread_number, out_dir, max_ID, min_len, min_ovl, min_sim, min_overlap, min_ovl_len)

    return "ntchap complete!"
