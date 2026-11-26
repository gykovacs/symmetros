"""Read a bundled record, or your own values, with the declared method.
    python examples/read_a_record.py [record name]"""
import sys
import symmetros

name = sys.argv[1] if len(sys.argv) > 1 else 'nippur'
print('bundled records:', ', '.join(symmetros.data.names()))
a = symmetros.analyse(name, B=999)
for s in a.systems:
    print(s)
print(a.table().head(10))
