clear all;
tic

N=4;  kappa_a=1;  F1 = 0.01;J=0.512859;G=0.000627742;U=0.3;
M=200;

% Define cavity field and atomic operators
a = tensor(destroy(N),identity(N));
b = tensor(identity(N),destroy(N));
 for m=1:M
  m
         detla1=4*m/M-2;
            
        
           xx(m)=detla1;
      
   
     
    
        
H =  detla1*a'*a+ detla1*b'*b+U*a'*a'*a*a+U*b'*b'*b*b ...
+J*(a'*b+b'*a)+   G*(b'*b'+b*b)+F1*(a'+a);

  LH = -i * (spre(H) - spost(H));
        
       
          
          L1=kappa_a/2*(2*spre(a)*spost(a')-spre(a'*a)-spost(a'*a));
          L2=kappa_a/2*(2*spre(b)*spost(b')-spre(b'*b)-spost(b'*b));
       
       
L = LH+L1+L2;
% Find steady state
rhoss = steady(L);
   
         
           
          gg(m)=trace((a'*a'*a*a)*rhoss)/(trace(a'*a*rhoss))^2;
         p1(m)=rhoss(5,5);
     
  end
 




 figure
plot(xx,log(abs(gg)),xx,log(abs(p1)))





%  figure
% mesh(xx1,xx,log(abs(nn)))

% figure
% plot(xx1,p0,xx1,(p01),xx1,(p02),xx1,(p03))
%  figure
%  plot(xx1,log(abs(bb)),xx1,log(abs(nn1)))
%  figure
%  plot(xx1,p10,xx1,nn)
%   figure
%  plot(xx1,p01,xx1,nn1)
