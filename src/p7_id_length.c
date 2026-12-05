/* P7_ID_LENGTH_LIST: the length of each target sequence, by its internal
 * ID. The batch search's reader records each sequence's length as it reads
 * the target; the merge gives the hits their sequences' full lengths, and
 * splicing looks up each graph's sequence length.
 *
 * Contents:
 *   1. The P7_ID_LENGTH_LIST object
 */
#include "p7_config.h"

#include "easel.h"

#include "bath.h"


/*****************************************************************
 * 1. The P7_ID_LENGTH_LIST object
 *****************************************************************/

/* Function:  p7_id_length_Create()
 * Synopsis:  Create a list of sequence lengths.
 *
 * Purpose:   Create an empty list of sequence lengths with room for
 *            <size> sequences. The list grows as needed.
 *
 * Returns:   a pointer to the new <P7_ID_LENGTH_LIST>.
 *
 * Throws:    <NULL> on allocation failure.
 */
P7_ID_LENGTH_LIST *
p7_id_length_Create(int size)
{
  P7_ID_LENGTH_LIST *list = NULL;
  int                status;

  ESL_ALLOC(list, sizeof(P7_ID_LENGTH_LIST));
  list->id_lengths = NULL;
  list->count      = 0;
  list->size       = size;

  ESL_ALLOC(list->id_lengths, sizeof(P7_ID_LENGTH) * size);
  return list;

 ERROR:
  p7_id_length_Destroy(list);
  return NULL;
}

/* Function:  p7_id_length_Destroy()
 * Synopsis:  Free a list of sequence lengths.
 *
 * Purpose:   Free <list>. <list> may be <NULL>.
 *
 * Returns:   (void)
 */
void
p7_id_length_Destroy(P7_ID_LENGTH_LIST *list)
{
  if (list == NULL) return;

  free(list->id_lengths);
  free(list);
}

/* Function:  p7_id_length_Add()
 * Synopsis:  Record the length of a sequence or a window of it.
 *
 * Purpose:   Record length <L> for the sequence with internal ID <id>.
 *            If <id> is the last ID in <list>, <L> replaces its length:
 *            a long sequence is read as several windows, and the last
 *            window's update gives the sequence's full length.
 *            Sequences are added in the order they are read.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
p7_id_length_Add(P7_ID_LENGTH_LIST *list, int id, int64_t L)
{
  int status;

  if (list->count > 0 && list->id_lengths[list->count-1].id == id) {
    list->id_lengths[list->count-1].length = L;
    return eslOK;
  }

  if (list->count == list->size) {
    ESL_REALLOC(list->id_lengths, sizeof(P7_ID_LENGTH) * list->size * 10);
    list->size *= 10;
  }

  list->id_lengths[list->count].id     = id;
  list->id_lengths[list->count].length = L;
  list->count++;
  return eslOK;

 ERROR:
  return status;
}

/* Function:  p7_id_length_AssignLengths()
 * Synopsis:  Give hits their target sequences' full lengths.
 *
 * Purpose:   Set the target length <L> in the alignment display of each
 *            hit in <th> to the full length of its sequence in <list>.
 *            <th> must be sorted by sequence index
 *            (<p7_tophits_SortBySeqidxAndAlipos()>), and every hit's
 *            sequence must be in <list>.
 *
 * Returns:   <eslOK>.
 */
int
p7_id_length_AssignLengths(const P7_ID_LENGTH_LIST *list, P7_TOPHITS *th)
{
  int i;
  int j = 0;

  for (i = 0; i < th->N; i++) {
    while (th->hit[i]->seqidx != list->id_lengths[j].id) j++;
    if (th->hit[i]->dcl[0].ad != NULL) th->hit[i]->dcl[0].ad->L = list->id_lengths[j].length;
  }
  return eslOK;
}
