#include "c_arr.h"
#include "klib/kvec.h"
#include "pbwt.h"
#include "pbwt_col.h"
#include "phi.h"
#include "utils.h"
#include <arg.h>
#include <stdio.h>
#include <time.h>

int main(int argc, char **argv) {

  if (argc < 2) {
    fprintf(stderr, "Usage: %s <index|query|stats> [options]\n", argv[0]);
    fprintf(stderr, "Try '%s --help' for more information.\n", argv[0]);
    return 1;
  }

  struct arguments args = {0};
  char *cmd = argv[1];

  if (strcmp(cmd, "index") == 0) {
    argp_parse(&index_argp, argc - 1, argv + 1, 0, 0, &args);
    if (args.threads <= 0) {
      args.threads = 1;
      fprintf(stderr, "Threads not specified: using 1 thread\n");
    }
    // printf("INDEX: %s -> %s\n", args.input_file, args.output_file);
    fprintf(stderr, "mupbwt index with %d threads\n", args.threads);
    pbwt pbwt;
    struct timespec STARTM, ENDM;
    clock_gettime(CLOCK_MONOTONIC, &STARTM);
    pbwt_build(args.input_file, &pbwt, args.threads);
    clock_gettime(CLOCK_MONOTONIC, &ENDM);
    double wall_time =
        ENDM.tv_sec - STARTM.tv_sec + (ENDM.tv_nsec - STARTM.tv_nsec) / 1e9;

    fprintf(stderr, "mupbwt construction in %fs\n", wall_time);

    // print_pbwt(&pbwt);
    clock_t START = clock();
    /* FILE *out = fopen(args.output_file, "wb"); */
    /* if (!out) { */
    /*   perror("fopen"); */
    /*   return 1; */
    /* } */
    /* if (pbwt_serialize(out, &pbwt) != 0) { */
    /*   fprintf(stderr, "Serialization error\n"); */
    /*   fclose(out); */
    /*   return 1; */
    /* } */
    if (pbwt_serialize_gz(args.output_file, &pbwt) != 0) {
      fprintf(stderr, "Gzip Serialization error\n");
      return 1;
    }
    /* fclose(out); */
    fprintf(stderr, "mupbwt disk dump in %fs\n",
            (float)(clock() - START) / CLOCKS_PER_SEC);
    /* for (size_t i = 0; i < pbwt.n_sites; i++) { */
    /*   print_pa(&pbwt, i); */
    /* } */
    /* for (size_t i = 0; i < pbwt.n_sites; i++) { */
    /*   print_da(&pbwt, i); */
    /* } */
    /* print_pbwt(&pbwt); */
    free_pbwt(&pbwt);
    /* START = clock(); */
    /* FILE *in = fopen(args.output_file, "rb"); */
    /* pbwt_deserialize(in, &pbwt); */
    /* fclose(in); */
    /**/
    /* fprintf(stderr, "P-Move load from disk in %fs\n", */
    /*         (float)(clock() - START) / CLOCKS_PER_SEC); */
    /* print_pbwt(&pbwt); */
    /* print_pa(&pbwt, 1); */
    /**/
    /* free_pbwt(&pbwt); */

  } else if (strcmp(cmd, "query") == 0) {
    argp_parse(&query_argp, argc - 1, argv + 1, 0, 0, &args);
    if (args.threads <= 0) {
      args.threads = 1;
      fprintf(stderr, "Threads not specified: using 1 thread\n");
    }
    fprintf(stderr, "mupbwt query with %d threads\n", args.threads);
    clock_t START = clock();
    /* pbwt pbwt; */
    /* FILE *in = fopen(args.input_file, "rb"); */
    /* pbwt_deserialize(in, &pbwt); */
    /* fclose(in); */
    /* if (pbwt_deserialize_gz(args.input_file, &pbwt) != 0) { */
    /*   fprintf(stderr, "load error %s\n", args.input_file); */
    /*   return 1; */
    /* } */
    /* fprintf(stderr, "mupbwt load from disk in %fs\n", */
    /*         (float)(clock() - START) / CLOCKS_PER_SEC); */
    struct timespec STARTM, ENDM;
    clock_gettime(CLOCK_MONOTONIC, &STARTM);
    /* pbwt_query(&pbwt, args.query_file, args.threads); */
    pbwt_query_batch(args.input_file, args.query_file, args.threads);
    clock_gettime(CLOCK_MONOTONIC, &ENDM);
    double wall_time =
        ENDM.tv_sec - STARTM.tv_sec + (ENDM.tv_nsec - STARTM.tv_nsec) / 1e9;

    fprintf(stderr, "Smems computed in %fs\n", wall_time);

    /* free_pbwt(&pbwt); */
    // print_pbwt(&pbwt);

  } else if (strcmp(cmd, "stats") == 0) {
    argp_parse(&stats_argp, argc - 1, argv + 1, 0, 0, &args);
    if (args.threads <= 0) {
      args.threads = 1;
      fprintf(stderr, "Threads not specified: using 1 thread\n");
    }

    fprintf(stderr, "mupbwt stats with %d threads\n", args.threads);
    clock_t START = clock();
    pbwt pbwt;
    /* FILE *in = fopen(args.input_file, "rb"); */
    /* pbwt_deserialize(in, &pbwt); */
    /* fclose(in); */
    if (pbwt_deserialize_gz(args.input_file, &pbwt) != 0) {
      fprintf(stderr, "load error %s\n", args.input_file);
      return 1;
    }

    fprintf(stderr, "mupbwt load from disk in %fs\n",
            (float)(clock() - START) / CLOCKS_PER_SEC);

    pbwt_print_size(&pbwt);
    free_pbwt(&pbwt);
  } else {
    fprintf(stderr, "Unknown command '%s'\n", cmd);
    fprintf(stderr, "Try '%s --help'\n", argv[0]);
    return 1;
  }

  // pbwt pbwt;
  //  pbwt_build(argv[1], &pbwt);
  /* // print_pbwt(&pbwt); */
  /* fprintf(stderr, "%d x %d\n", pbwt.n_haps, pbwt.n_sites); */
  /* for (size_t i = 0; i < pbwt.n_sites; i++) { */
  /*   print_pa(&pbwt, i); */
  /* } */
  /* printf("\n"); */
  /* // print_da(&pbwt, 1); */
  /* for (size_t i = 0; i < pbwt.n_sites; i++) { */
  /*   print_da(&pbwt, i); */
  /* } */
  /**/
  /* for (size_t i = 0; i < pbwt.n_sites - 1; i++) { */
  /*   print_for(&pbwt, i); */
  /* } */
  /**/
  /* for (size_t i = 1; i < pbwt.n_sites; i++) { */
  /*   print_back(&pbwt, i); */
  /* } */
  /**/
  /* for (size_t i = 0; i < pbwt.n_sites; i++) { */
  /*   print_lce(&pbwt, i); */
  /* } */
  /* print_lce(&pbwt, 11); */
  /* clock_t START = clock(); */
  /* for (size_t i = 0; i < pbwt.n_haps; i++) { */
  /*   print_row(&pbwt, i); */
  /* } */
  /**/
  /* fprintf(stderr, "reconstruction in %fs\n", */
  /*         (float)(clock() - START) / CLOCKS_PER_SEC); */

  /* FILE *out = fopen(argv[2], "wb"); */
  /* if (!out) { */
  /*   perror("fopen"); */
  /*   return 1; */
  /* } */
  /* if (pbwt_serialize(out, &pbwt) != 0) { */
  /*   fprintf(stderr, "Serialization error\n"); */
  /*   fclose(out); */
  /*   return 1; */
  /* } */
  /* fclose(out); */
  // print_pbwt(&pbwt);
  /**/

  // free_pbwt(&pbwt);

  /* FILE *in = fopen(argv[2], "rb"); */
  /* pbwt_deserialize(in, &pbwt); */
  /* // print_pbwt(&pbwt); */
  /**/
  /* fclose(in); */
  /* uint8_t q_t[] = {0, 1, 0, 0, 1, 0, 1, 0, 0, 0, 1, 1, 1, 0, 1}; */
  /* c_bv q = c_bv_from_uint8(q_t, 15); */
  /* compute_ms(&pbwt, &q, 0); */
  /**/
  /* free_pbwt(&pbwt); */
  /**/
  return 0;
}
