%tight binding with nearest neighbor of cove-GNR with 3 main hexagons
%Parameter
V=-2.7; %nearest neighor interaction

%construct Hamitonian
N=100; %resolution of ka
H=zeros(30);
ka=linspace(0,pi/3/sqrt(3),N);
set1=[1,6;3,8;5,14;7,28;9,16;11,2;13,30;15,20;19,18;21,4;23,10;25,12;27,22;29,24];
set2=[1,8;3,20;5,28;7,18;9,2;11,4;15,6;17,30;19,14;21,16;23,12;25,22;27,10;29,26];
E=zeros(30,N);
for k=1:N
    for m=1:13
        i=m*2-1;
        H(i,i+1)=V;
        H(i+1,i)=conj(H(i,i+1));
    end
    for m=1:14
        i=set1(m,1);
        j=set1(m,2);
        H(i,j)=V*exp(-1i*sqrt(3)/2*ka(k));
        H(j,i)=conj(H(i,j));
    end
    for m=1:14
        i=set2(m,1);
        j=set2(m,2);
        H(i,j)=V*exp(1i*sqrt(3)/2*ka(k));
        H(j,i)=conj(H(i,j));
    end
    E(:,k)=eig(H);
end

%plot energy bands
hold on
for i=1:30
    plot (ka,E(i,:),'-k');
end
hold off
box on
axis([-inf,inf,-8,2]);
xticks([0,pi/sqrt(3)/3]);
xticklabels({'0','\pi/3^{1.5}'});
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('cove-GNR','FontSize',24);
xlabel('ka_{0}','FontSize',22');
ylabel('E (eV)','FontSize',22');