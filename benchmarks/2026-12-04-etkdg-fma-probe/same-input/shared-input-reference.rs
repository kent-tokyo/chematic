use std::io::{self,BufRead};
fn main(){
 let mode:usize=std::env::args().nth(1).unwrap().parse().unwrap();
 for (idx,line) in io::stdin().lock().lines().enumerate(){
  let line=line.unwrap();let mut it=line.split_whitespace();let n:usize=it.next().unwrap().parse().unwrap();
  let b:Vec<f64>=(0..n*n).map(|_|it.next().unwrap().parse().unwrap()).collect();
  let p:Vec<f64>=(0..n*3).map(|_|it.next().unwrap().parse().unwrap()).collect();
  let mut dist=Vec::new();for i in 1..n{for j in 0..i{let l=b[i*n+j];let u=b[j*n+i];if u-l<=5.0{dist.push((i,j,u*u,l*l));}}}
  let mut e=0.;let mut g=vec![0.;n*3];
  for &(i,j,ub2,lb2) in &dist {
   let mut d2=0.;for k in 0..3 {let d=p[3*i+k]-p[3*j+k];d2=if mode&1!=0 {d.mul_add(d,d2)} else {d2+d*d};}
   let mut val=0.;if d2>ub2{val=(d2/ub2)-1.;}else if d2<lb2{val=((2.*lb2)/(lb2+d2))-1.;}
   if val>0. {e=if mode&2!=0 {val.mul_add(val,e)} else {e+val*val};}
   let (d,pre)=if d2>ub2{let d=d2.sqrt();(d,4.*(((d*d)/ub2)-1.)*(d/ub2))}else if d2<lb2{let d=d2.sqrt();let l2d2=d2+lb2;(d,8.*lb2*d*(1.-2.*lb2/l2d2)/(l2d2*l2d2))}else{continue};
   for k in 0..3{let p1=3*i+k;let p2=3*j+k;let dg=if d>0. {pre*(p[p1]-p[p2])/d}else{pre*(p[p1]-p[p2])};g[p1]+=dg;g[p2]-=dg;}
  }
  print!("{} {:.17e}",idx,e); for v in g {print!(" {:.17e}",v);}println!();
 }
}
