function show(elements3,elements4,coordinates,u)
trisurf(elements3,coordinates(:,1),coordinates(:,2),u',...
    'facecolor','interp')
hold on
trisurf(elements4,coordinates(:,1),coordinates(:,2),u',...
    'facecolor','interp')
hold off
view(10,40);
title('Solution of the Problem')