"""Read only identifiers at frozen entries and metadata of needed baskets."""
import csv
import re
import uproot
from hashlib import sha256
from prepare_transport import CASE, TAGS, source
from select_pairs import TPC

HODO = "/group/had/sks/Users/sryuta/JPARC2025E72/root/run03774/run03774_Hodo.root"
assert sha256((CASE/"tags.tsv").read_bytes()).hexdigest()==TAGS
code = source()
assert code == (CASE/"transport.cc").read_text()
with (CASE/"tags.tsv").open() as f:
    manifest = list(csv.DictReader(f, delimiter="\t"))
assert len(manifest)==len({r["event"] for r in manifest})==16
for path, name in [(TPC,"tpc"),(HODO,"hodo")]:
    tree = uproot.open(path)[name]
    assert tree.num_entries == 817332
    fields = re.findall('"([^"]+)"',re.search(name+r'_names\[\]=\{([^}]+)',code)[1])
    total=0
    for field in fields:
        assert field not in ("pid","pair_pid") and not field.startswith("lambda")
        b=tree[field]
        baskets=set()
        for row in manifest:
            n=int(row["entry"])
            baskets.update(i for i,_ in b.entries_to_ranges_or_baskets(n,n+1))
            if field in ("event_number","run_number"):
                assert int(b.array(entry_start=n,entry_stop=n+1,library="np")[0])==int(row[field.split("_")[0]])
        total+=sum(b.basket_compressed_bytes(i) for i in baskets)
    print(name,len(fields),"branches",total,"compressed bytes; all IDs OK")
