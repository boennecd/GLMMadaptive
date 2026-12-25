extern int ProfilerStart(const char *fname);
extern void ProfilerStop(void);
void sample_start(char **name, int *ok) { *ok = ProfilerStart(*name); }
void sample_stop(void) { ProfilerStop(); }
