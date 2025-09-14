clear all;
tic

N=4;  kappa_a=1;  F1 = 0.01;
M=50;

% Define cavity field and atomic operators
a = tensor(destroy(N),identity(N));
b = tensor(identity(N),destroy(N));
 for m=1:M
     m
     U=10*m/M-5;
     xx(m)=U;
     
     for m1=1:M
           detla1=10*m1/M-5;
             J=detla1; 
         G= (F1^2 *(kappa_a^4 + 6 *kappa_a^2* detla1^2 + 40* detla1^4))/(24* detla1^5);
     xx1(m1)= detla1;
      
   
     
    
        
H =  detla1*a'*a+ detla1*b'*b+U*a'*a'*a*a+U*b'*b'*b*b ...
+J*(a'*b+b'*a)+   G*(b'*b'+b*b)+F1*(a'+a);

  LH = -i * (spre(H) - spost(H));
        
       
          
          L1=kappa_a/2*(2*spre(a)*spost(a')-spre(a'*a)-spost(a'*a));
          L2=kappa_a/2*(2*spre(b)*spost(b')-spre(b'*b)-spost(b'*b));
       
       
L = LH+L1+L2;
% Find steady state
rhoss = steady(L);
   
%            if  trace((a'*a'*a*a)*rhoss)/(trace(a'*a*rhoss))^2>=5;
%            gg(m,m1)=3;
%            end
%            if trace((a'*a'*a*a)*rhoss)/(trace(a'*a*rhoss))^2<5;
%                 gg(m,m1)=trace((a'*a'*a*a)*rhoss)/(trace(a'*a*rhoss))^2;
%            end
%            if trace((a'*a'*a'*a*a*a)*rhoss)/(trace(a'*a*rhoss))^3>=5;
%                ggg(m,m1)=5;
%            end
%            if trace((a'*a'*a'*a*a*a)*rhoss)/(trace(a'*a*rhoss))^3<5;trace((a'*a'*a'*a*a*a)*rhoss)/(trace(a'*a*rhoss))^3>=5
%                ggg(m,m1)=trace((a'*a'*a'*a*a*a)*rhoss)/(trace(a'*a*rhoss))^3;
%            end
         
          
           gg(m,m1)=trace((a'*a'*a*a)*rhoss)/(trace(a'*a*rhoss))^2;
          %p1(m,m1)=rhoss(5,5);
           
     end
  end
 
% g(m)=expect(a'*a'*a*a,rhoss);
%  e(m)=expect(a'*a+b'*b,rhoss);

for m=1:M
     detlaa=10*m/M-5;  
    xx2(m)= detlaa;
    yy(m)= (kappa_a^4 + 12* kappa_a^2 *detlaa^2 - 32* detlaa^4)/(48* detlaa^3);
end

 figure
mesh(xx1,xx,log(abs(gg)))
hold on
plot(xx2,yy)



