function junction3acircles(centers,vector,N)
%plot DOS of junction 3 (a) with circles
p=zeros(6,2);
for i=1:6
    p(i,:)=[cos(pi*i/3-pi/6),sin(pi*i/3-pi/6)];
end
%position of each atom
r1=zeros(30,2);
r1(3,:)=centers(8,:)+p(3,:);
r1(4,:)=centers(8,:)+p(4,:);
r1(6,:)=centers(3,:)+p(3,:);
r1(7,:)=centers(3,:)+p(4,:);
r1(8,:)=centers(8,:)+p(5,:);
r1(9,:)=centers(14,:)+p(4,:);
r1(10,:)=centers(3,:)+p(2,:);
r1(11,:)=centers(3,:)+p(5,:);
r1(12,:)=centers(9,:)+p(4,:);
r1(13,:)=centers(14,:)+p(5,:);
r1(14,:)=centers(19,:)+p(4,:);
r1(15,:)=centers(4,:)+p(3,:);
r1(16,:)=centers(4,:)+p(4,:);
r1(17,:)=centers(9,:)+p(5,:);
r1(18,:)=centers(14,:)+p(4,:);
r1(19,:)=centers(19,:)+p(5,:);
r1(20,:)=centers(1,:)+p(3,:);
r1(21,:)=centers(1,:)+p(4,:);
r1(22,:)=centers(4,:)+p(5,:);
r1(23,:)=centers(10,:)+p(4,:);
r1(24,:)=centers(15,:)+p(5,:);
r1(25,:)=centers(19,:)+p(6,:);
r1(26,:)=centers(1,:)+p(2,:);
r1(27,:)=centers(1,:)+p(5,:);
r1(28,:)=centers(5,:)+p(4,:);
r1(29,:)=centers(16,:)+p(3,:);
r1(30,:)=centers(16,:)+p(4,:);
r2=zeros(34,2);
r2(1,:)=centers(2,:)+p(3,:);
r2(2,:)=centers(2,:)+p(4,:);
r2(3,:)=centers(5,:)+p(5,:);
r2(4,:)=centers(11,:)+p(4,:);
r2(5,:)=centers(16,:)+p(5,:);
r2(6,:)=centers(2,:)+p(2,:);
r2(7,:)=centers(2,:)+p(5,:);
r2(8,:)=centers(6,:)+p(4,:);
r2(9,:)=centers(11,:)+p(5,:);
r2(10,:)=centers(17,:)+p(4,:);
r2(11,:)=centers(2,:)+p(1,:);
r2(12,:)=centers(2,:)+p(6,:);
r2(13,:)=centers(6,:)+p(5,:);
r2(14,:)=centers(12,:)+p(4,:);
r2(15,:)=centers(17,:)+p(5,:);
r2(16,:)=centers(20,:)+p(4,:);
r2(17,:)=centers(7,:)+p(3,:);
r2(18,:)=centers(7,:)+p(4,:);
r2(19,:)=centers(12,:)+p(5,:);
r2(20,:)=centers(18,:)+p(4,:);
r2(21,:)=centers(20,:)+p(5,:);
r2(22,:)=centers(7,:)+p(2,:);
r2(23,:)=centers(7,:)+p(5,:);
r2(24,:)=centers(13,:)+p(4,:);
r2(25,:)=centers(18,:)+p(5,:);
r2(26,:)=centers(20,:)+p(6,:);
r2(27,:)=centers(7,:)+p(1,:);
r2(28,:)=centers(7,:)+p(6,:);
r2(29,:)=centers(13,:)+p(5,:);
r2(30,:)=centers(18,:)+p(6,:);
r2(33,:)=centers(13,:)+p(1,:);
r2(34,:)=centers(13,:)+p(6,:);
%plot circles
q=linspace(0,2*pi,100);
A=sum(abs(vector.^2));
R1=zeros(30,1); %radius of each circle at left part
R1(3)=sqrt(abs(vector(30*(N-1)+3)).^2/A)*sqrt(1.5);
R1(4)=sqrt(abs(vector(30*(N-1)+4)).^2/A)*sqrt(1.5);
for i=6:30
    R1(i)=sqrt(abs(vector(30*(N-1)+i)).^2/A)*sqrt(1.5);
end
R2=zeros(34,1); %radius of each circle at right part
for i=1:30
    R2(i)=sqrt(abs(vector(30*N+i)).^2/A)*sqrt(1.5);
end
R2(33)=sqrt(abs(vector(30*N+33)).^2/A)*sqrt(1.5);
R2(34)=sqrt(abs(vector(30*N+34)).^2/A)*sqrt(1.5);
hold on
plot(r1(3,1)+R1(3)*cos(q),r1(3,2)+R1(3)*sin(q),'-r');
plot(r1(4,1)+R1(4)*cos(q),r1(4,2)+R1(4)*sin(q),'-r');
for i=6:30
    plot(r1(i,1)+R1(i)*cos(q),r1(i,2)+R1(i)*sin(q),'-r');
end
for i=1:30
    plot(r2(i,1)+R2(i)*cos(q),r2(i,2)+R2(i)*sin(q),'-r');
end
plot(r2(33,1)+R2(33)*cos(q),r2(33,2)+R2(33)*sin(q),'-r');
plot(r2(34,1)+R2(34)*cos(q),r2(34,2)+R2(34)*sin(q),'-r');
hold off
end

