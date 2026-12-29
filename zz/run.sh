#!/bin/bash
# usage: run.sh SHARD SHARDS: both builds on each public file of this shard
set -u
z=$GITHUB_WORKSPACE/zz; o=$RUNNER_TEMP/out; mkdir -p $RUNNER_TEMP/src $o/base $o/head
python3 -I - $1 $2 > $RUNNER_TEMP/ids <<'E'
import json,sys,os,subprocess,hashlib
z=os.environ['GITHUB_WORKSPACE']+'/zz'; s,n=map(int,sys.argv[1:])
rows=sorted(json.load(open(z+'/files.json')),key=lambda x:-x['size'])
for x in rows[s::n]:
    p=os.environ['RUNNER_TEMP']+'/src/%s.step'%x['id']
    subprocess.run(['curl','-sSfL','--retry','5','-o',p,x['url']])
    if os.path.exists(p) and hashlib.sha256(open(p,'rb').read()).hexdigest()==x['sha256']: print(x['id'])
    else: print('BAD',x['id'],file=sys.stderr)
E
one() {
  id=$1; tag=$2; o=$RUNNER_TEMP/out/$tag; z=$GITHUB_WORKSPACE/zz; b=$RUNNER_TEMP/bin-$tag
  timeout 600 $b/open_probe $RUNNER_TEMP/src/$id.step $id $o > $o/$id.open.jsonl 2> $o/$id.open.err || echo "{\"id\":\"$id\",\"exit\":$?}" >> $o/$id.open.jsonl
  timeout 1500 $b/ops_probe $RUNNER_TEMP/src/$id.step $z/jobs/$id.json $o mesh > $o/$id.jsonl 2> $o/$id.err || echo "{\"id\":\"$id\",\"exit\":$?}" >> $o/$id.jsonl
  timeout 900 $RUNNER_TEMP/occt/bin/python -I $z/check.py $z/jobs/$id.json $o $id > $o/$id.check 2> /dev/null
  rm -f $o/$id.*.step; find $o -name "$id*.err" -size -1 -delete
}
export -f one
# One file at a time on two of the four cores, the two builds beside each other.
while read id; do one $id base & one $id head & wait; done < $RUNNER_TEMP/ids
