if fail = LoadPackage("AutoDoc", ">= 2016.01.21") then
    Error("AutoDoc 2016.01.21 or newer is required");
fi;
AutoDoc(rec(
    scaffold := rec(
        TitlePage := false,
        includes := [ "chapters.xml" ],
        bib := "imgbib.xml",
        entities := rec(
            see := "<Alt Only=\"LaTeX\">$\\to$</Alt><Alt Not=\"LaTeX\">--&tgt;</Alt>",
        ),
    ),
    gapdoc := rec(
        LaTeXOptions := rec( LateExtraPreamble := "\\usepackage{graphicx}" ),
    ),
));

QUIT;
