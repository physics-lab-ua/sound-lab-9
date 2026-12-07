function pitch(buf,sr,rms){if(rms<0.0012)return null;let stride=Math.max(1,Math.floor(sr/12000)),rate=sr/stride,n=Math.floor(buf.length/stride),x=new Float32Array(n);let mean=0;for(let i=0;i<n;i++){let v=0;for(let j=0;j<stride;j++)v+=buf[i*stride+j];x[i]=v/stride;mean+=x[i]}mean/=n;for(let i=0;i<n;i++)x[i]-=mean;let lo=Math.max(2,Math.floor(rate/1800)),hi=Math.min(Math.floor(rate/35),Math.floor(n/2)-2);if(hi<=lo)return null;let d=new Float32Array(hi+2),sum=0,window=n-hi-2;for(let lag=1;lag<=hi+1;lag++){let v=0;for(let j=0;j<window;j++){let a=x[j]-x[j+lag];v+=a*a}sum+=v;d[lag]=sum>0?v*lag/sum:1}let best=-1;for(let i=lo;i<=hi;i++){if(d[i]<.18){while(i<hi&&d[i+1]<d[i])i++;best=i;break}}if(best<0){let min=.30;for(let i=lo;i<=hi;i++)if(d[i]<min){best=i;min=d[i]}}if(best<0)return null;let a=d[best-1]||d[best],b=d[best],c=d[best+1],den=a-2*b+c,offset=den?Math.max(-.5,Math.min(.5,.5*(a-c)/den)):0;let hz=rate/(best+offset);return hz>=35&&hz<=1800?hz:null}

// Low-frequency ruler component, common to the measured pitch and the displayed waveform.
function rulerPitch(buf,sr){
  const stride=Math.max(1,Math.floor(sr/6000)),rate=sr/stride,n=Math.floor(buf.length/stride),x=new Float64Array(n);
  let mean=0;for(let i=0;i<n;i++){let v=0;for(let j=0;j<stride;j++)v+=buf[i*stride+j];x[i]=v/stride;mean+=x[i]}mean/=n;for(let i=0;i<n;i++)x[i]-=mean;
  // Two zero-phase low-pass passes reduce high harmonics and release-click noise.
  const a=1-Math.exp(-2*Math.PI*550/rate);for(let k=0;k<2;k++){for(let i=1;i<n;i++)x[i]=x[i-1]+a*(x[i]-x[i-1]);for(let i=n-2;i>=0;i--)x[i]=x[i+1]+a*(x[i]-x[i+1]);}
  const len=Math.min(n,Math.round(rate*.15));if(len<rate*.1)return null;
  let start=0,energy=0;for(let i=0;i<len;i++)energy+=x[i]*x[i];let best=energy;for(let i=len;i<n;i++){energy+=x[i]**2-x[i-len]**2;if(energy>best){best=energy;start=i-len+1}}
  const y=x.slice(start,start+len);let dc=y.reduce((s,v)=>s+v,0)/len;for(let i=0;i<len;i++)y[i]-=dc;
  let rms=Math.sqrt(y.reduce((s,v)=>s+v*v,0)/len);if(rms<.00045)return null;
  // Hann-windowed spectrum of the same 150 ms signal. Frequency interpolation follows the spectral peak.
  let N=1;while(N<len*3)N*=2;const re=new Float64Array(N),im=new Float64Array(N);
  for(let i=0;i<len;i++)re[i]=y[i]*(.5-.5*Math.cos(2*Math.PI*i/(len-1)));
  for(let i=1,j=0;i<N;i++){let bit=N>>1;for(;j&bit;bit>>=1)j^=bit;j^=bit;if(i<j){let v=re[i];re[i]=re[j];re[j]=v}}
  for(let size=2;size<=N;size*=2){let angle=-2*Math.PI/size,wr=Math.cos(angle),wi=Math.sin(angle);for(let j=0;j<N;j+=size){let r=1,q=0;for(let k=0;k<size/2;k++){let u=j+k,v=u+size/2,vr=re[v]*r-im[v]*q,vi=re[v]*q+im[v]*r;re[v]=re[u]-vr;im[v]=im[u]-vi;re[u]+=vr;im[u]+=vi;let t=r*wr-q*wi;q=r*wi+q*wr;r=t}}}
  const power=re.map((r,i)=>r*r+im[i]*im[i]),low=Math.ceil(20*N/rate),high=Math.floor(600*N/rate),band=Array.from(power.slice(low,high+1)).sort((a,b)=>a-b),floor=band[Math.floor(band.length/2)],top=band.at(-1);if(!(top>Math.max(floor*12,1e-12)))return null;
  const peaks=[];for(let k=low;k<=high;k++){if(power[k]<Math.max(top*.14,floor*12)||power[k]<=power[k-1]||power[k]<power[k+1])continue;let p=Math.log(power[k-1]+1e-30),q=Math.log(power[k]+1e-30),r=Math.log(power[k+1]+1e-30),den=p-2*q+r,offset=den?Math.max(-.5,Math.min(.5,.5*(p-r)/den)):0,hz=(k+offset)*rate/N;if(hz<20||hz>600)continue;
    let lag=Math.round(rate/hz),ab=0,aa=0,bb=0;for(let i=0;i<len-lag;i++){let u=y[i],v=y[i+lag];ab+=u*v;aa+=u*u;bb+=v*v}let c=aa*bb>0?ab/Math.sqrt(aa*bb):0;if(c>=.62)peaks.push({hz,confidence:c,power:power[k]});}
  if(!peaks.length)return null;
  // Prefer a lower real component only when its integer harmonic explains the stronger peak.
  let chosen=peaks.reduce((a,b)=>a.power>b.power?a:b);for(let p of peaks){let multiple=Math.round(chosen.hz/p.hz);if(multiple>=2&&multiple<=6&&Math.abs(chosen.hz/p.hz-multiple)<.12){chosen=p;break}}
  let wave=Array.from({length:300},(_,i)=>y[Math.floor(i*(len-1)/299)]);
  return {hz:chosen.hz,confidence:chosen.confidence,wave,waveMs:len/rate*1000};
}
