import pandas as pd
import networkx as nx
from collections import defaultdict
import itertools
import numpy as np
import re
from datetime import datetime
from copy import deepcopy

##### Define useful function #####


def flatten(xss):
    """flatten a list of list of string to a list of string, and put all the string in lower case and remove the space at the beginning and the end of the string.
    
    input:
    xss = list of list of string or list of string
    
    output:
    xss = list of string, the flattened list of string with all the string in lower case and without beginning and ending space"""
    #print(xss)

    # If the first element is itself a list, flatten the nested list structure
    # and normalize each string by lowercasing and trimming spaces.
    if type(xss[0])==list:
        return [x.lower().strip() for xs in xss for x in xs]

    # Otherwise return the input unchanged.
    # Note: in this branch strings are not normalized.
    return(xss)


def add_compact_nodes(G,dic_edges,nei,mode="cluster"):
    """From an original graph, add construction edges between the nodes that have the same neighbours, to make the graph more compact and easier to read, with the option to put all the nodes with more than a certain number of neighbours in the same cluster or to put them in a different cluster.

    input:
    G = networkx graph, the original graph
    dic_edges = dict, the dictionnary of the edges attributes
    nei = dict, the dictionnary of the neighbours of each node, the key of that dictionnary is the frozenset of the neighbours and the value is the set of nodes that have those neighbours
    mode = string, the mode of the compacting, if "cluster", all the nodes with the same neighbours will be put in the same cluster, if "compact_cluster", all the nodes with the same neighbours will be put in the same cluster and all the nodes with more than a certain number of neighbours will be put in a different cluster, with the name "Over_limit_neighbour"

    output:
    G = networkx graph, the graph with the compacting edges added
    dic_edges = dict, the dictionnary of the edges attributes with the compacting edges attributes added
    """

    # In "cluster" mode, remove the artificial group used for nodes
    # that exceed the neighbour limit.
    if mode=="cluster":
        nei.pop(frozenset({'Over_limit_neighbour'}))

    # Each key is a neighbour-set signature, and `nodes` contains all nodes
    # sharing that exact signature.
    for key,nodes in nei.items():

        # Connect all nodes sharing the same neighbour profile.
        # These are helper edges used for layout/visual compactness.
        for i,j in itertools.combinations(nodes,2):
            G.add_edge(i,j)

            # edge_num = -5 marks an artificial / construction edge
            # rather than a biological/data-derived edge.
            dic_edges[(i,j)]["edge_num"]=-5

            # These compacting edges should not be displayed in the final view.
            dic_edges[(i,j)]["visible_edge"]=False

            if mode=="compact_cluster":
                # Special handling for nodes grouped because they exceed
                # the neighbour-count threshold.
                if key==frozenset({'Over_limit_neighbour'}) and not "weight" in dic_edges[(i,j)]:
                    dic_edges[(i,j)]["weight"]=5
                    dic_edges[(i,j)]["type"]="over_limit"
                    dic_edges[(i,j)]["cluster"]="over_limit"
                else:
                    # Strong weight so nodes in the same cluster stay close
                    # during graph layout computation.
                    dic_edges[(i,j)]["weight"]=100
                    dic_edges[(i,j)]["type"]="cluster"
                    dic_edges[(i,j)]["cluster"]=" ".join(list(key))
            else:
                # Simpler compacting weight when only using generic clustering.
                dic_edges[(i,j)]["weight"]=15

    return(G,dic_edges)


def get_neig_dict(G,dic_node,limit=None):
    """Build a dictionary grouping non-viral nodes by their neighbour sets.

    input:
    G = networkx graph
    dic_node = dict of node attributes
    limit = int or None. If not None, nodes with at least `limit` neighbours
            are additionally grouped under the artificial neighbour key
            'Over_limit_neighbour'

    output:
    neig_dict = dict where:
        - key = frozenset of neighbours (or the artificial over-limit key)
        - value = set of nodes sharing that neighbour pattern
    """
    neig_dict=defaultdict(set)

    # Loop over every node in the graph.
    for name in G:

        # Only process non-viral nodes here, because the compacting logic
        # is intended for target nodes rather than virus nodes.
        if not dic_node[name]["Viral"]:
            nei_set=set([])

            # Collect all direct neighbours of the current node.
            for nei in G.neighbors(name):
                nei_set.add(nei)

            # Without a limit: group strictly by exact neighbour set.
            if limit==None:
                neig_dict[frozenset(nei_set)].add(name)
            else:
                # With a limit: nodes with many neighbours are additionally
                # grouped into a common artificial bucket.
                if len(nei_set)>=limit:
                    neig_dict[frozenset(set([f"Over_limit_neighbour"]))].add(name)

                # They are still also grouped by their exact neighbour set.
                neig_dict[frozenset(nei_set)].add(name)

    return(neig_dict)

##### import the datas #####


drug_kegg=pd.read_csv("../Data/20260427_drug_target/20260427_zscore_VendorTarget_KEGG_class_pathway_target_library_information_complete.csv") #Read the KEGG pathway and target information for each drugs as a dataframe called targets_complete


drug_kegg_pathway=drug_kegg[[type(i)==str for i in drug_kegg["TARGET_descriptions"]]] #Only keep the line with a target description
drug_kegg_pathway=drug_kegg_pathway[drug_kegg_pathway["is.hit"]==True] #Only keep the line with a hit in the experiment


#Target rename
target_rename={"CHRN (neuronal type)":"CHRN",
               "dihydrofolate reductase":"DHFR",
               "EGFR*":"EGRF"}

##### Graph creation #####

dic_node=defaultdict(dict)
dic_edge=defaultdict(dict)

G=nx.Graph()


dict_targ2drug=defaultdict(set)

for n, lines in drug_kegg_pathway.iterrows():
    targs=lines["TARGET_descriptions"]
    #print(targs)
    if type(targs)==str:
        # A given drug may have several targets encoded in one string.
        for targ_origin in re.split(r"[;|+]",targs):
            targ=targ_origin.strip()
            targ=target_rename.get(targ,targ) # Change the name of the nodes

            G.add_edge(lines["virus"],targ) # Add both virus and target to the graph, as well as an edge connecting them

            # Initialize node attributes for target nodes if this is the first time seen.
            if targ not in dic_node:
                dic_node[targ]["name"]=targ
                dic_node[targ]["num"]=0
                dic_node[targ]["Viral"]=False

            # Initialize edge attributes for virus-target links.
            if (targ,lines["virus"]) not in dic_edge:
                dic_edge[(targ,lines["virus"])]["edge_num"]=0

            # Count how many times this target appears in the dataset
            # and how many times this virus-target association occurs.
            dic_node[targ]["num"]+=1
            if lines["virus"] not in dic_node[targ]:
                dic_node[targ][lines["virus"]]=0
            dic_node[targ][lines["virus"]]+=1
                
            dic_edge[(targ,lines["virus"])]["edge_num"]+=1

            # Mark this as a real data edge, unlike later compacting edges.
            dic_edge[(targ,lines["virus"])]["visible_edge"]=True
            dic_edge[(targ,lines["virus"])]["weight"]=5
            dic_edge[(targ,lines["virus"])]["type"]="dataset"
            dic_edge[(targ,lines["virus"])]["cluster"]="none"
            dict_targ2drug[targ].add(lines["KEGG_Drug_ID"])

for i in drug_kegg_pathway["virus"].unique():
    # Initialize node attributes for virus nodes.
    dic_node[i]["name"]=i
    dic_node[i]["Viral"]=True
    dic_node[i]["num"]=-10
    dic_node[i]["origin_name"]=i



# Build neighbour-signature groups for non-viral nodes.
# Here limit=3 means nodes with 3 or more neighbours are also grouped
# in the artificial "Over_limit_neighbour" bucket.
nei_dict=get_neig_dict(G,dic_node=dic_node,limit=3)

# Add artificial clustering edges to improve graph compactness in the layout.
G,dic_edge=add_compact_nodes(deepcopy(G),dic_edges=deepcopy(dic_edge),nei=deepcopy(nei_dict),mode="compact_cluster")


# Write all collected node and edge metadata into the NetworkX graph.
nx.set_node_attributes(G,dic_node)
nx.set_edge_attributes(G,dic_edge)
nx.set_node_attributes(G,{key:{"nb_drug":len(dict_targ2drug.get(key,""))} for key in G.nodes()})




##### Generating layout with neato, then use it as initial position for forceatlas2 to have a more compact layout #####

# First compute an initial layout with Graphviz/neato.
pos_neato=nx.nx_agraph.graphviz_layout(G,prog="neato")#,args='-x')

for i,elem in pos_neato.items():
    # Convert positions from tuples to numpy arrays for use as initial positions
    # in the force-directed layout refinement.
    pos_neato[i]=np.array(list(elem))

# Refine the layout with ForceAtlas2 starting from the neato result.
# The artificial edge weights help cluster similar nodes together.
pos_neato_forceatlas2=nx.forceatlas2_layout(G,pos_neato,max_iter=10000,weight="weight",strong_gravity=False,scaling_ratio=100.0)

second=defaultdict(dict)
for i in pos_neato_forceatlas2:
    # Store final x/y coordinates as node attributes.
    # Multiplication by 1 currently leaves values unchanged,
    # but may have been kept for easy rescaling.
    second[i]["x"]=pos_neato_forceatlas2[i][0]*1 
    second[i]["y"]=pos_neato_forceatlas2[i][1]*1 

nx.set_node_attributes(G,second)

# Export the final annotated graph to GraphML,
# with today's date in the output filename.
nx.write_graphml(G,f"./{datetime.today().strftime('%Y%m%d')}_neato_limit3_cluster_V3.graphml")


