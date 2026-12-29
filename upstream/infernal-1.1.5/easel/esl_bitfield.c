/* CMflash distribution: optional driver code omitted. */
/* esl_bitfield : compact bit flags
 * 
 * Contents:
 *   1. ESL_BITFIELD
 */
#include <esl_config.h>

#include <string.h>

#include "easel.h"
#include "esl_bitfield.h"


/*****************************************************************
 * 1. ESL_BITFIELD
 *****************************************************************/

/* Function:  esl_bitfield_Create()
 * Synopsis:  Create a new bitfield.
 * Incept:    SRE, Sun 14 Apr 2019 [DL4378 LHR-BOS]
 *
 * Purpose:   Create a new bitfield of size <nb> bits, with all bits
 *            initialized to off.
 */
ESL_BITFIELD *
esl_bitfield_Create(int nb)
{
  ESL_BITFIELD *b = NULL;
  int nu = (nb + 63) / 64;
  int status;

  ESL_DASSERT1(( nb >= 1 ));

  ESL_ALLOC(b, sizeof(ESL_BITFIELD));
  b->b = NULL;

  ESL_ALLOC(b->b, sizeof(uint64_t) * nu);
  memset((void *) b->b, 0, sizeof(uint64_t) * nu);
  b->nb = nb;
  return b;
  
 ERROR:
  esl_bitfield_Destroy(b);
  return NULL;
}


/* Function:  esl_bitfield_Count()
 * Synopsis:  Return the number of bits that are set.
 * Incept:    SRE, Thu 18 Apr 2019
 */
int
esl_bitfield_Count(const ESL_BITFIELD *b)
{
  int n = 0;
  int i;

  for (i = 0; i < b->nb; i++)
    if (esl_bitfield_IsSet(b, i)) n++;
  return n;
}


/* Function:  esl_bitfield_Destroy()
 * Synopsis:  Frees an <ESL_BITFIELD>
 */
void
esl_bitfield_Destroy(ESL_BITFIELD *b)
{
  if (b) free(b->b);
  free(b);
}
