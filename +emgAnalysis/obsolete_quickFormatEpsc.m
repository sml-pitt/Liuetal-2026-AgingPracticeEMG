function obsolete_quickFormatEpsc(path)
    close all;
    uiopen(path,1)
    s = findobj('type','legend'); delete(s)
    set(gcf,'renderer','painters')
    path = strrep(path,'.fig','');
    saveas(gcf,path,'epsc')
    saveas(gcf,path,'png')
    clc;
end