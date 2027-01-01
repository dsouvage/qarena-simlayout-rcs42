"""Machine profiles of the sim-layout board (site key simlayout): exact constants and their sources, read by simlayout.py.

Pure data: one literal assignment, read with ast.literal_eval (never imported or executed). simlayout.py pins this file by its
SHA-256, so an edit makes every verification end in status error instead of changing a score. SPEC_sim s4: changing a profile
makes a new cell; it never changes a rule under existing records.

Units: bytes, bytes per second (decimal: 1 GB/s = 10^9 bytes/s, per direction), seconds, floating-point operations per second;
every number is an exact decimal rational, written as a string where it is not an integer. Sources: SPEC_sim s4 (Machine
profiles; Frozen Frontier routes), discussion/batch16/chair_sim.md, chair_sim_review.md item 2; the figures were checked on
2026-11-19 (runs/qa_spec16_sim/hw_notes.md).
"""
PROFILES = {'J': {'name': 'JUPITER Booster',
       'device': 'NVIDIA GH200 Grace Hopper superchip, one Hopper GPU per rank',
       'devices_per_node': 4,
       'device_bits': 2,
       'hbm_bytes': 96000000000,
       'local_bits': {'c64': 33, 'c128': 32},
       'beta_hbm': '4000000000000',
       'peak_flops': {'c64': '67000000000000', 'c128': '34000000000000'},
       'links': [[0, 1, '150000000000'],
                 [0, 2, '150000000000'],
                 [0, 3, '150000000000'],
                 [1, 2, '150000000000'],
                 [1, 3, '150000000000'],
                 [2, 3, '150000000000']],
       'routes': {},
       'nic': {'beta': '25000000000', 'flows_per_nic': 1, 'attached_to': [0, 1, 2, 3]},
       'alpha': '1/500000',
       'chunk_bytes': 67108864,
       'launch': '1/200000',
       'width_cap': 7,
       'sources': {'S1': ['https://apps.fz-juelich.de/jsc/hps/jupiter/configuration.html',
                          '4x NVIDIA GH200 Grace-Hopper Superchip; 96 GB HBM3 memory at 4 TB/s; NVLink 4 GPU-to-GPU '
                          'links, 300 GB/s between pairs of GPUs (150 GB/s per direction); Network: 4x InfiniBand '
                          'NDR200 (Connect-X7); 200 Gbit/s per HCA (800 Gbit/s per node)'],
                   'S2': ['https://apps.fz-juelich.de/jsc/hps/jupiter/affinity.html',
                          'nvidia-smi topo -m: every GPU pair NV6; GPU0 ... NIC0 NODE SYS SYS SYS (NIC i serves GPU '
                          'i)'],
                   'S3': ['NVIDIA GH200 data sheet (Mar 2025), '
                          'https://www.nvidia.com/en-us/data-center/grace-hopper-superchip/',
                          'FP64 34 teraFLOPS; FP32 67 teraFLOPS (vector, no tensor cores); 96GB HBM3; Up to 4TB/s'],
                   'S8': ['https://arxiv.org/abs/2408.14090',
                          'message start-up alpha = 2 us is assumed; nearest published: 2.03 us (InfiniBand HDR, GPU '
                          'buffers, same switch)']}},
 'F': {'name': 'Frontier',
       'device': 'one Graphics Compute Die (GCD) of an AMD MI250X per rank',
       'devices_per_node': 8,
       'device_bits': 3,
       'hbm_bytes': 64000000000,
       'local_bits': {'c64': 32, 'c128': 31},
       'beta_hbm': '1600000000000',
       'peak_flops': {'c64': '23950000000000', 'c128': '23950000000000'},
       'links': [[0, 1, '200000000000'],
                 [2, 3, '200000000000'],
                 [4, 5, '200000000000'],
                 [6, 7, '200000000000'],
                 [0, 6, '100000000000'],
                 [2, 4, '100000000000'],
                 [0, 2, '50000000000'],
                 [1, 3, '50000000000'],
                 [1, 5, '50000000000'],
                 [3, 7, '50000000000'],
                 [4, 6, '50000000000'],
                 [5, 7, '50000000000']],
       'routes': {'0-3': 1,
                  '0-4': 2,
                  '0-5': 1,
                  '0-7': 6,
                  '1-2': 0,
                  '1-4': 5,
                  '1-6': 0,
                  '1-7': 3,
                  '2-5': 4,
                  '2-6': 0,
                  '2-7': 3,
                  '3-4': 2,
                  '3-5': 1,
                  '3-6': 7,
                  '4-7': 5,
                  '5-6': 4},
       'nic': {'beta': '25000000000', 'flows_per_nic': 2, 'attached_to': [1, 3, 5, 7]},
       'alpha': '1/500000',
       'chunk_bytes': 67108864,
       'launch': '1/200000',
       'width_cap': 6,
       'model_decisions': ['Indirect pairs: a pair without a direct link uses the two-hop route d - w - e whose '
                           'bottleneck bandwidth min(beta(d, w), beta(w, e)) is largest, ties to the lowest w; the '
                           'same route in both directions (the routes table).',
                           'Forwarding: the intermediate GCD forwards in hardware, without relay memory and without a '
                           "forwarding phase; a directed link's load is the sum of the flows routed over it, and a "
                           'round costs its busiest directed link.',
                           'NIC path: the NIC of MI250X package j hangs off GCD 2j+1; GCD 2j reaches it over the '
                           'sibling link (200 GB/s per direction), which is never the busiest resource of a network '
                           'round.'],
       'sources': {'S4': ['https://docs.olcf.ornl.gov/systems/frontier_user_guide.html (node diagram '
                          'Frontier_Node_Diagram.jpg)',
                          '[4x] AMD MI250X, each with 2 Graphics Compute Dies (GCDs) for a total of 8 GCDs per node; '
                          '64 GB of high-bandwidth memory (HBM2) which can be accessed at a peak of 1.6 TB/s; 200 GB/s '
                          '(in each direction simultaneously); the peak bandwidth ranges from 50-100 GB/s based on the '
                          'number of Infinity Fabric connections; [4x] HPE Slingshot 200 Gbps (25 GB/s) NICs providing '
                          'a node-injection bandwidth of 800 Gbps (100 GB/s); each GPU has a peak performance of 23.9 '
                          'TFLOPS (vector-based double-precision)'],
                   'S5': ['https://arxiv.org/abs/2410.00801',
                          "Infinity Fabric study on an MI250X node similar to Frontier's: confirms 11 of the 12 direct "
                          'pairs (not 2-4); all other GCDs can be reached through two hops from GCD0'],
                   'S6': ['AMD CDNA 2 white paper, '
                          'https://www.amd.com/content/dam/amd/en/documents/instinct-business-docs/white-papers/amd-cdna2-white-paper.pdf',
                          'MI250X: up to 3.2TB/sec of HBM bandwidth per package (1.6 TB/s per GCD)'],
                   'S7': ['https://www.amd.com/en/products/accelerators/instinct/mi200/mi250x.html',
                          'Peak Single Precision (FP32) Performance 47.9 TFLOPs (per package; 23.95 per GCD)'],
                   'S8': ['https://arxiv.org/abs/2408.14090',
                          'message start-up alpha = 2 us is assumed; nearest published: 3.7 to 5.7 us (Slingshot, GPU '
                          'buffers)']}},
 'Jtoy': {'name': 'JUPITER Booster, two devices per node (debug profile)',
          'device': 'NVIDIA GH200, as J',
          'devices_per_node': 2,
          'device_bits': 1,
          'hbm_bytes': 96000000000,
          'local_bits': {'c64': 'n-2', 'c128': 'n-2'},
          'beta_hbm': '4000000000000',
          'peak_flops': {'c64': '67000000000000', 'c128': '34000000000000'},
          'links': [[0, 1, '150000000000']],
          'routes': {},
          'nic': {'beta': '25000000000', 'flows_per_nic': 1, 'attached_to': [0, 1]},
          'alpha': '1/500000',
          'chunk_bytes': 67108864,
          'launch': '1/200000',
          'width_cap': 2,
          'sources': {'J': ['profile J',
                            "J's constants with 2 devices per node and L = n - 2 (SPEC_sim s4, debug cell sl-toy5)"]}}}
