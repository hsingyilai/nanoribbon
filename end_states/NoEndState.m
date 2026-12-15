%case with no end state at all
%parameter
t=-2.7; %nearest neighor interaction
N=30; %number of cells

%construct Hamiltonian
H=zeros(26*N);
set1=[1,2;1,4;3,2;3,6;5,4;5,6;5,28;7,6;7,8;9,8;9,10;9,21;11,10;11,12;11,23;13,12;13,14;15,14;15,17;16,12;16,17;16,40;18,17;18,19;18,24;20,19;20,26;22,21;22,23;22,36;25,24;25,26;25,45];
set2=[1,2;1,4;3,2;3,6;3,-18;5,4;5,6;5,28;7,6;7,8;7,-5;9,8;9,10;9,21;11,10;11,12;11,23;13,12;13,14;13,-3;15,14;15,17;15,-2;16,12;16,17;16,40;18,17;18,19;18,24;20,19;20,26;22,21;22,23;22,36;25,24;25,26;25,45];
set3=[1,2;1,4;3,2;3,6;3,-18;5,4;5,6;7,6;7,8;7,-5;9,8;9,10;9,21;11,10;11,12;11,23;13,12;13,14;13,-3;15,14;15,17;15,-2;16,12;16,17;18,17;18,19;18,24;20,19;20,26;22,21;22,23;25,24;25,26];

for k=1:33
    i=set1(k,1);
    j=set1(k,2);
    H(i,j)=t;
    H(j,i)=conj(H(i,j));
end
for n=2:N-1
    for k=1:37
        i=26*(n-1)+set2(k,1);
        j=26*(n-1)+set2(k,2);
        H(i,j)=t;
        H(j,i)=conj(H(i,j));
    end
end
for k=1:33
    i=26*(N-1)+set3(k,1);
    j=26*(N-1)+set3(k,2);
    H(i,j)=t;
    H(j,i)=conj(H(i,j));
end

E=eig(H);

% plot energy levels
figure('Position', [1400 500 220 320]);
hold on
for i=1:26*N
    plot([0,1],[E(i),E(i)],'r-');
end
hold off
box on
axis([-inf,inf,-inf,inf]);
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
ylabel('E (eV)','FontSize',22');
xticklabels({});

%plot hexagons
centers=zeros(11*(N-2)+3+12,2);
for i=1:6
    centers(i,:)=[-1.5,(4-i)*sqrt(3)-sqrt(3)/2];
end
for i=7:11
    centers(i,:)=[0,(9-i)*sqrt(3)];
end
for i=2:N-2
    for j=1:11
        centers((i-1)*11+j,:)=centers(j,:)+[3*(i-1),0];
    end
end
centers(11*(N-2)+1,:)=[-4.5,5*sqrt(3)/2];
centers(11*(N-2)+2,:)=[-3,sqrt(3)*2];
centers(11*(N-2)+3,:)=[-3,-sqrt(3)];
for i=1:6
    centers(11*(N-2)+3+i,:)=[(N-3)*3+1.5,(4-i)*sqrt(3)-sqrt(3)/2];
end
for i=1:4
    centers(11*(N-2)+9+i,:)=[(N-2)*3,(2-i)*sqrt(3)];
end
centers(11*(N-2)+14,:)=[(N-2)*3+1.5,sqrt(3)/2];
centers(11*(N-2)+15,:)=[(N-2)*3+1.5,-5*sqrt(3)/2];

figure;
armchairhexagon(centers);

%plot lines to seperate cells
line1=[-3,7*sqrt(3)/2;-3,2*sqrt(3);0,sqrt(3);0,0;-1.5,-sqrt(3)/2;-1.5,-3*sqrt(3)/2;0,-2*sqrt(3);0,-7*sqrt(3)/2];
line2=line1;
line2(:,1)=line1(:,1)+3;
line3=line2;
line3(:,1)=line2(:,1)+3;

hold on
plot(line1(:,1),line1(:,2),':b','LineWidth',1.5);
plot(line2(:,1),line2(:,2),':b','LineWidth',1.5);
plot(line3(:,1),line3(:,2),':b','LineWidth',1.5);
hold off

%highlight the unit cell
cell=[1.5,5*sqrt(3)/2;3,sqrt(3);3,0;3,-sqrt(3);4.5,-5*sqrt(3)/2];
armchairblue(cell);

hold on
plot([2,2.5],[4*sqrt(3)/2,3*sqrt(3)/2],'-b','LineWidth',2.5);
plot([4,3.5],[-4*sqrt(3)/2,-3*sqrt(3)/2],'-b','LineWidth',2.5);
hold off