#include <locale.h>

/* Force the DLL-import form even when the toolchain's headers use a direct call. */
__declspec(dllimport) char *setlocale(int, const char *);

char *test_imported_setlocale(int category, const char *locale)
{
    return setlocale(category, locale);
}
