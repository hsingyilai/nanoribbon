%animation of varying k in 13 aGNR
%set parameters
t=-2.7;
N=100; %points for band structure
uka=linspace(0,pi/3,N);
E=zeros(26,N);

%construct Hamiltonian
H=zeros(26);
set1=zeros(12,2);
for i=1:12
    set1(i,:)=[2*i+1,2*i];
end
set2=zeros(12,2);
for i=1:12
    set2(i,:)=[2*i-1,2*i];
end
set2(2,:)=[3,14];
set2(7,:)=[13,24];
set2(12,:)=[25,26];
set3=[1,4;3,6;5,2;7,14;9,16;11,18;13,20;15,8;17,10;19,12;21,24;23,26;25,22];

for j=1:N
    ka=uka(j);
    for i=1:12
        H(set1(i,1),set1(i,2))=exp(-1i*ka/2)*t;
        H(set1(i,2),set1(i,1))=conj(H(set1(i,1),set1(i,2)));
        H(set2(i,1),set2(i,2))=exp(-1i*ka/2)*t;
        H(set2(i,2),set2(i,1))=conj(H(set2(i,1),set2(i,2)));
        H(set3(i,1),set3(i,2))=exp(1i*ka)*t;
        H(set3(i,2),set3(i,1))=conj(H(set3(i,1),set3(i,2)));
    end
    H(set3(13,1),set3(13,2))=exp(1i*ka)*t;
    H(set3(13,2),set3(13,1))=conj(H(set3(13,1),set3(13,2)));
    E(:,j)=eig(H);
end


%plot energy bands and make movie
figure('Position', [1300 300 500 700]);
for j=1:N
    plot(uka,E(1,:),'-k','LineWidth',1.5);
    set(gcf,'color','w');
    hold on
    for i=2:26
        plot (uka,E(i,:),'-k','LineWidth',1.5);
    end
    plot(uka(1,j),E(1,j),'or','MarkerSize',9,'MarkerFace','r');
    hold off
    box on
    pbaspect([1.2,2,1]);
    axis([-inf,inf,-9,9]);
    xticks([0,pi/6,pi/3]);
    xticklabels({'0','\pi/2','\pi'});
    ax=gca;
    set(ax,'FontSize',24,'LineWidth',1.5);
    getframe;
end