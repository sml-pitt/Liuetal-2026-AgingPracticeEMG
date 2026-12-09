classdef obsolete_rmBadMscMtd
    %enum class for predefined bad muscle removal method
    enumeration
        none %don't perform bad msucle removal
        aggressive %remove bad muscles stored in an excel file, remove anything that was marked as potentially suspecious
        conservative %remove bad muscles stored in an excel file, remove only the ones stored as absolutely have to remove
    end
end