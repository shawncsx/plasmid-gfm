import json, sys
d = json.load(open(sys.argv[1]))
es = d["esearchresult"]; ids = es["idlist"]
print("count", es.get("count"), "got", len(ids))
open(sys.argv[2], "w").write("\n".join(ids) + "\n")
print("wrote", sys.argv[2])