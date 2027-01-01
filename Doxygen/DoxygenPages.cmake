# Copies the pages in docs/ for Doxygen and translates what GitHub and Doxygen write differently:
#
#   GitHub (docs/*.md)                    Doxygen
#   $...$ and $$...$$                     \f$...\f$ and \f[...\f]
#   # Title                               # Title {#page}, with the file name as label for @ref
#   [cfvtool_mesh](../src/cfvtool.h)      @ref cfvtool_mesh
#
# Doxygen understands links between the pages, such as [Title](page.md), without help. Code is not
# treated differently, so a page must not contain dollar signs outside formulas.
#
# Usage: cmake -DINPUT=<docs> -DOUTPUT=<copy> -P DoxygenPages.cmake

file(REMOVE_RECURSE "${OUTPUT}")
file(GLOB pages "${INPUT}/*.md")
foreach(page IN LISTS pages)
    get_filename_component(name "${page}" NAME_WE)
    file(READ "${page}" text)
    string(REGEX REPLACE "^(# [^\r\n]+)" "\\1 {#${name}}" text "${text}")
    string(REGEX REPLACE "\\$\\$([^$]+)\\$\\$" "\\\\f[\\1\\\\f]" text "${text}")
    string(REGEX REPLACE "\\$([^$\n]+)\\$" "\\\\f$\\1\\\\f$" text "${text}")
    string(REGEX REPLACE "\\[(cfvtool_[a-z_]+)\\]\\(\\.\\./src/[^)]*\\)" "@ref \\1" text "${text}")
    file(WRITE "${OUTPUT}/${name}.md" "${text}")
endforeach()
