import torch

pocket_dict = torch.load("./data/prepared_with_pocket_alignment.pt")

for rid in pocket_dict:

    pos = pocket_dict[rid]['pocket_coords']

    dist = torch.cdist(pos, pos)

    edge = ((dist < 8.0) & (dist > 0)).nonzero().t()

    pocket_dict[rid]['pocket_edge_index'] = edge

torch.save(
    pocket_dict,
    "./data/prepared_with_pocket_alignment_edge.pt"
)
