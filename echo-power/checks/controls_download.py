sources=[
    ('0.0000', '1MptbksdOpsGN_srn1AD5SQEDUdi2lVXw', 3017198368, '766aea6284d994adca3851ef0a52e661e1f5cc51b57051c41b92663953b21957'),
    ('0.0029', '1dtfx7OIq-lbyGdvY90dr_Vk8bR-KmdVK', 1883398568, '0864b2ef8411b96454c0bfac17d6765a5000f38f48fdaac25d4064d863e87c3a'),
]

if __name__=='__main__':
    import sys
    from pathlib import Path
    from download import get
    folder=Path(sys.argv[1])
    folder.mkdir(parents=True,exist_ok=True)
    for source in sources:get(folder,source)
