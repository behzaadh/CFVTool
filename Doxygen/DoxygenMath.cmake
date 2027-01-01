# Copies the pages in docs/ for Doxygen and translates their formulas.
#
# The pages use the notation that GitHub displays, $...$ and $$...$$. Doxygen only knows
# \f$...\f$ and \f[...\f]. Code is not treated differently, so a page must not contain
# other dollar signs.
#
# Usage: cmake -DINPUT=<docs> -DOUTPUT=<copy> -P DoxygenMath.cmake

file(REMOVE_RECURSE "${OUTPUT}")
file(GLOB pages "${INPUT}/*.md")
foreach(page IN LISTS pages)
    file(READ "${page}" text)
    string(REGEX REPLACE "\\$\\$([^$]+)\\$\\$" "\\\\f[\\1\\\\f]" text "${text}")
    string(REGEX REPLACE "\\$([^$\n]+)\\$" "\\\\f$\\1\\\\f$" text "${text}")
    get_filename_component(name "${page}" NAME)
    file(WRITE "${OUTPUT}/${name}" "${text}")
endforeach()
