#ifndef CALLDB_H
#define CALLDB_H

// Load callsign list from MASTER.SCP (returns number of unique callsigns loaded, or -1 if file not found)
int calldb_load(const char *path);

// Check if callsign (or its base callsign with /P, /M, /4, etc. stripped) exists in the loaded database
int calldb_exists(const char *callsign);

// Return total number of loaded callsigns (0 if no database loaded)
int calldb_count(void);

// Free loaded callsign table
void calldb_free(void);

#endif // CALLDB_H
