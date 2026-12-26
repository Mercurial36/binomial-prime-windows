'use strict';
const assert = require('node:assert/strict');
function primes(k,H) {
  const ps=[];
  for(let p=Math.floor(k/2)+1;2*p<=k+2*H;p++){
    let d=2;
    while(d*d<=p && p%d) d++;
    if(d*d>p) ps.push(p);
  }
  return ps;
}
// Count via Legendre's formula, without using the short-window argument.
function valuation(n,p) {
  let v=0;
  while(n>0){n=Math.floor(n/p);v+=n;}
  return v;
}
function direct(k,ps,n) {
  return ps.filter(p=>valuation(n,p)===valuation(k,p)+valuation(n-k,p)).length;
}
// Enumerate all rows by a sweep over exact Lucas intervals.
// Low digit passes on [jp-u,jp). The next digit must be positive.
function sweep(k,ps,compare=false) {
  const start=2*k, end=k*k;
  const events=[];
  for(const p of ps) {
    const u=2*p-k;
    assert(p<k && k<2*p);
    for(let j=Math.floor(start/p)+1;(j-1)*p<end;j++){
      if((j-1)%p===0) continue;
      const a=Math.max(start,j*p-u), b=Math.min(end,j*p);
      if(a<b) events.push(2*a+1,2*b);
    }
  }
  events.sort((a,b)=>a-b);
  const hist=Array(ps.length+1).fill(0);
  let prev=start,c=0,best=-1,row=0;
  function segment(r) {
    if(r>prev && c>best){best=c;row=prev;}
    if(compare)for(let n=prev;n<r;n++)assert.equal(direct(k,ps,n),c);
    hist[c]+=r-prev;
    prev=r;
  }
  for(const e of events){segment(Math.floor(e/2));c+=(e%2?1:-1);}
  segment(end);
  assert.equal(c,0);
  assert.equal(hist.reduce((a,b)=>a+b),end-start);
  return {best,row,hist};
}
function cluster(k,ps) {
  let best=0, i=0, U=0;
  for(let j=0;j<ps.length;j++){
    const u=2*ps[j]-k;
    while(2*(2*ps[i]-k)<=u)i++;
    if(j-i+1>best){best=j-i+1;U=u;}
  }
  return {best,U};
}
for(let k=32;k<=140;k++){
  const ps=primes(k,Math.floor(k/8));
  sweep(k,ps,true);
}
console.log('Legendre agrees with the sweep on every row for k=32..140.');
console.log('k H primes cluster actualMaxMissed firstMaxRow witnessRow rowsMissingAtLeast40Percent');
for(const k of [1000,2000,4000,8000,16000,32000]){
  const H=Math.floor(k**0.6), ps=primes(k,H);
  const a=sweep(k,ps), b=cluster(k,ps);
  const tail=a.hist.slice(Math.ceil(2*ps.length/5)).reduce((x,y)=>x+y,0);
  assert.equal(direct(k,ps,2*k+b.U),b.best);
  assert.equal(direct(k,ps,a.row),a.best);
  console.log(k,H,ps.length,b.best,a.best,a.row,2*k+b.U,tail);
}

// Exact summation of the piecewise linear model, plus a scaled CDF.
// This checks the limiting constants, not the prime number theorem.
function model(q) {
  // alpha=1/q. Multiply each model mass by 2q to stay integral.
  let total=0n, firstQuarter=0n;
  for(let j=4;j<2*q;j++) {
    const mass=BigInt(j)*BigInt(2*q-j);
    total+=mass;
    if(2*j<=q)firstQuarter+=mass;
  }
  const Q=BigInt(q);
  assert.equal(total, (8n*Q**3n-2n*Q)/6n - (12n*Q-14n));
  return [Number(total)/(2*q**3),Number(firstQuarter)/Number(total)];
}
console.log('q  normalizedModelMass  firstQuarterShare');
for(const q of [10,100,1000,10000])console.log(q,...model(q));
console.log('Limits',2/3,5/32);
