{
  // Used only by genie::MarleyDeExcitation through genie::MarleyInterface/DeExcitationOnly.
  // MARLEY generates no primary interaction here: GENIE (interaction + INCL++ cascade)
  // supplies the excited remnant of each event and MARLEY only de-excites it.
  // Explicit null (not omitted), so that MARLEY skips that setup instead of failing.
  // The seed is set from the GENIE seed by genie::MarleyInterface.
  reactions: null,
  source: null,
}
