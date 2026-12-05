#ifndef CALLDB_H
#define CALLDB_H

#include <stddef.h>

int calldb_load(const char *path);
int calldb_exists(const char *call);
int calldb_count(void);
void calldb_free(void);

#endif // CALLDB_H
