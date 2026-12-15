#include <stddef.h>
#include <sys/time.h>

#include "get_time.h"

/* Возвращает астрономическое время в сотых долях секунды */
long int get_full_time(void)
{
    struct timeval buf;

    gettimeofday(&buf, NULL);
    return (long int)buf.tv_sec * 100L + (long int)buf.tv_usec / 10000L;
}
