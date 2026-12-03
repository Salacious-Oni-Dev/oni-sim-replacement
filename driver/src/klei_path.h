#ifndef KLEI_PATH_H
#define KLEI_PATH_H

#include <cstdio>
#include <cstdlib>

// Default is the game build 744825 file (md5 ef7a7644...) kept in vendor-backup so the
// tools do not depend on the live game install. ONI_KLEI_SIMDLL overrides it.
inline const char* KleiSimDllPath() {
  const char* env = getenv("ONI_KLEI_SIMDLL");
  const char* path = (env && env[0] != '\0') ? env : "..\\vendor-backup\\SimDLL.dll";
  static bool logged = false;
  if (!logged) {
    logged = true;
    fprintf(stderr, "klei oracle: %s\n", path);
  }
  return path;
}

#endif  // KLEI_PATH_H
