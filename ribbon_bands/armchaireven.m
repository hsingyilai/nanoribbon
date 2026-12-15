%armchair type nano ribbon with N=even and zigzag cell
%set parameters
N=4;
ep=0;
t=-3;
Nka=200;
uka=linspace(0,pi/3,Nka);
E=zeros(2*N,Nka); 

%construct Hamitonian
H=zeros(2*N,2*N);
for j=1:Nka
    ka=uka(j);
    for i=1:2*N  
        H(i,i)=ep;
    end
    for i=1:(N-2)/2
        H(2*i,2*i+1)=t*exp(-1i*ka/2);
        H(N-1+2*i,N+2*i)=t*exp(-1i*ka/2);
        H(2*i,2*i-1)=t*exp(-1i*ka/2);
        H(N+1+2*i,N+2*i)=t*exp(-1i*ka/2);
    end
    H(2*N-1,2*N)=t*exp(-1i*ka/2);
    H(N,N-1)=t*exp(-1i*ka/2);
    for i=1:N/2
        H(2*i,2*i+N)=t*exp(1i*ka);
    end
    for i=1:N/2
        H(N-1+2*i,2*i-1)=t*exp(1i*ka);
    end
    for i=1:N/2-1
        H(2*i-1,2*i)=t*exp(1i*ka/2);
        H(N+2*i,N+1+2*i)=t*exp(1i*ka/2);
        H(1+2*i,2*i)=t*exp(1i*ka/2);
        H(N+2*i,N-1+2*i)=t*exp(1i*ka/2);
    end
    H(N-1,N)=t*exp(1i*ka/2);
    H(2*N,2*N-1)=t*exp(1i*ka/2);
    for i=1:N/2
        H(2*i-1,2*i-1+N)=t*exp(-1i*ka);
        H(N+2*i,2*i)=t*exp(-1i*ka);
    end
    %solve for eigen energies
    E(:,j)=eig(H);
end

%plot energy bands
hold on
for i=1:2*N
    plot (uka,E(i,:),'-k');
end
hold off
box on
axis([-inf,inf,-10,10]);
xticks([0,pi/6,pi/3]);
xticklabels({'0','\pi/6','\pi/3'});
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('Armchair','FontSize',24);
xlabel('ka_{0}','FontSize',22');
ylabel('E (eV)','FontSize',22');