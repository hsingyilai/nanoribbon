%try the N=3 zigzag ribbon with limited length
%parameters
V=-2.7;
N=30; %number of cells

%construct Hamitonian
H=zeros(6*N-2);

%part 1
H(1,2)=V; 
H(2,1)=V;
H(4,5)=V;
H(5,4)=V;
H(4,2)=V;
H(2,4)=V;
H(1,3)=V;
H(3,1)=V;
H(4,7)=V;
H(7,4)=V;
%part 2
for n=2:N-1
    i=6*(n-1)-1+1;
    H(i,i+1)=V;
    H(i+1,i)=V;
    H(i,i-3)=V;
    H(i-3,i)=V;
    H(i,i+3)=V;
    H(i+3,i)=V;
    i=6*(n-1)-1+5;
    H(i,i+1)=V;
    H(i+1,i)=V;
    H(i,i-3)=V;
    H(i-3,i)=V;
    H(i,i+3)=V;
    H(i+3,i)=V;
    i=6*(n-1)-1+3;
    H(i,i-3)=V;
    H(i-3,i)=V;
    H(i,i+3)=V;
    H(i+3,i)=V;
end
%part 3
i=6*(N-1)-1+1;
H(i,i+1)=V;
H(i+1,i)=V;
H(i,i-3)=V;
H(i-3,i)=V;
i=6*(N-1)-1+3;
H(i,i-3)=V;
H(i-3,i)=V;
H(i,i+2)=V;
H(i+2,i)=V;
i=6*(N-1)-1+4;
H(i,i+1)=V;
H(i+1,i)=V;
H(i,i-2)=V;
H(i-2,i)=V;

[eignV,D]=eig(H);
E=zeros(6*N-2,1);
for i=1:6*N-2
    E(i)=D(i,i);
end


% plot energy levels
% hold on
% for i=1:6*N-2
%     plot([0,1],[E(i),E(i)],'r-');
% end
% hold off
% box on
% axis([-inf,inf,-inf,inf]);
% ax=gca;
% set(ax,'FontSize',20,'LineWidth',1.5);
% title('zigzag3','FontSize',24);
% ylabel('E (eV)','FontSize',22');

%plot DOS on hexagons
%assign center for each hexagon
centers=zeros(2*N-2,2);
for i=1:N-1
    centers(2*i-1,:)=[sqrt(3)*(i-1),0];
    centers(2*i,:)=[sqrt(3)*(i-0.5),-1.5];
end
[r]=zigzagposition(centers);
A=sum(abs(eignV(:,3*N-1)).^2);
hold on
for i=1:6*N-2
    plot(r(i,1),r(i,2),'or','MarkerSize',abs(eignV(i,3*N-1)).^2/A*200,'MarkerFace','r'); %plot circles with total size=200
end
hold off
zigzaghexagon(centers);