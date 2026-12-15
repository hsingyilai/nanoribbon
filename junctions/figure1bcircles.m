function figure1bcircles(centers,vector)
%draw circles on hexagons to represent density of states for figure 1 (b)
%position of six corners of hexagon
p=zeros(6,2);
for i=1:6
    p(i,:)=[cos(pi*i/3-pi/6),sin(pi*i/3-pi/6)];
end
%position of each atom
r=zeros(28,2);
r(1,:)=centers(1,:)+p(3,:);
r(2,:)=centers(1,:)+p(4,:);
r(3,:)=centers(4,:)+p(3,:);
r(4,:)=centers(4,:)+p(4,:);
r(5,:)=centers(1,:)+p(5,:);
r(6,:)=centers(7,:)+p(3,:);
r(7,:)=centers(7,:)+p(4,:);
r(8,:)=centers(4,:)+p(5,:);
r(9,:)=centers(2,:)+p(4,:);
r(10,:)=centers(7,:)+p(2,:);
r(11,:)=centers(7,:)+p(5,:);
r(12,:)=centers(5,:)+p(4,:);
r(13,:)=centers(2,:)+p(5,:);
r(14,:)=centers(8,:)+p(4,:);
r(15,:)=centers(7,:)+p(1,:);
r(16,:)=centers(7,:)+p(6,:);
r(17,:)=centers(5,:)+p(5,:);
r(18,:)=centers(3,:)+p(4,:);
r(19,:)=centers(8,:)+p(5,:);
r(20,:)=centers(6,:)+p(3,:);
r(21,:)=centers(6,:)+p(4,:);
r(22,:)=centers(3,:)+p(5,:);
r(23,:)=centers(8,:)+p(6,:);
r(24,:)=centers(6,:)+p(2,:);
r(25,:)=centers(6,:)+p(5,:);
r(26,:)=centers(3,:)+p(6,:);
r(27,:)=centers(6,:)+p(1,:);
r(28,:)=centers(6,:)+p(6,:);
%plot circles
q=linspace(0,2*pi,100);
A=sum(abs(vector).^2);
R=zeros(28,1); %radius of each circle
for i=1:28
    R(i)=sqrt(abs(vector(i)).^2/A)*sqrt(0.75);
end
hold on
for i=1:28
    plot(r(i,1)+R(i)*cos(q),r(i,2)+R(i)*sin(q),'-r');
end
hold off
end

