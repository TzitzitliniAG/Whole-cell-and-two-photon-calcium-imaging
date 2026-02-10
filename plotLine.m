function plotLine(X,Y,color)

if nargin==2
    % default
    color = [0 0 0];
end

plot(X,Y,'-','color',color,'Markersize',3,'MarkerFaceColor',color)
%set(gcf,'position',[10 10 300 200])
%set(gcf,'position',[10 10 220 150])

