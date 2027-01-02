{
  description = "Dodo — A Stata-compatible runtime written in Rust";

  inputs = {
    nixpkgs.url = "github:rstats-on-nix/nixpkgs/2026-11-30";
    flake-utils.url = "github:numtide/flake-utils";
    rhea = {
      url = "github:b-rodrigues/rhea";
      flake = false;
    };
  };

  outputs = { self, nixpkgs, flake-utils, rhea }:
    flake-utils.lib.eachDefaultSystem (system:
      let
        pkgs = nixpkgs.legacyPackages.${system};

        mkRustPackage = { pname, description }:
          pkgs.rustPlatform.buildRustPackage {
            inherit pname;
            version = "0.1.0";
            src = ./.;

            cargoLock = {
              lockFile = ./Cargo.lock;
            };

            cargoBuildFlags = [ "--package" "${pname}" ];
            cargoTestFlags = [ "--package" "${pname}" ];

            nativeBuildInputs = [ pkgs.pkg-config ];

            meta = with pkgs.lib; {
              inherit description;
              license = licenses.eupl12;
              mainProgram = pname;
              platforms = platforms.unix;
            };
          };

        rheaR = pkgs.rPackages.buildRPackage {
          name = "rhea";
          src = rhea;
          propagatedBuildInputs = with pkgs.rPackages; [
            S7
            haven
            jsonlite
            processx
            testthat
          ];
        };

        rEnv = pkgs.rWrapper.override {
          packages = with pkgs.rPackages; [
            FinTS
            KFAS
            betareg
            censReg
            cmprsk
            did
            difR
            dplyr
            flexmix
            flexsurv
            geigen
            glmnet
            glmmTMB
            haven
            icenReg
            jsonlite
            lavaan
            lme4
            lmerTest
            maxLik
            meta
            metafor
            mice
            mirt
            mixmeta
            mlogit
            mvtnorm
            nlme
            numDeriv
            ordinal
            pbkrtest
            pscl
            psychmeta
            quadprog
            sampleSelection
            sandwich
            statmod
            survival
            testthat
            tidyr
            truncreg
            vars
          ] ++ [ rheaR ];
        };

        dodo = mkRustPackage {
          pname = "dodo";
          description = "A Stata-compatible runtime written in Rust";
        };

        stata-corpus = mkRustPackage {
          pname = "stata-corpus";
          description = "Discovery, collection, analysis, and benchmarking tools for the Dodo Stata corpus";
        };
      in
      {
        packages = {
          default = dodo;
          inherit dodo stata-corpus;
        };

        apps = {
          default = {
            type = "app";
            program = "${dodo}/bin/dodo";
          };
          stata-corpus = {
            type = "app";
            program = "${stata-corpus}/bin/stata-corpus";
          };
        };

        devShells.default = pkgs.mkShell {
          packages = with pkgs; [
            cargo
            rustc
            rustfmt
            clippy
            rust-analyzer
            pkg-config
            git
            curl
            poppler-utils
            rEnv
          ];

          shellHook = ''
            echo "Dodo development environment"
            echo "  cargo build -p dodo          - Build the runtime"
            echo "  cargo build -p stata-corpus  - Build the corpus tooling"
            echo "  cargo test                   - Run workspace tests"
            echo "  cargo run -p dodo            - Run the dodo binary"
            echo "  cargo run -p stata-corpus -- --help - Run the corpus CLI"
            echo "  Rscript tests/r/testthat.R   - Run R/haven/testthat oracle tests"
            echo "  ./scripts/fetch-stata-manual.sh <entry> - Fetch & convert a Stata manual PDF locally"
          '';
        };
      });
}
